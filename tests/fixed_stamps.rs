//! Fixed stamp batches (M10 0.5e): once a load has verified a MOSFET's
//! element list against the recorded stamp sequence, later loads add its
//! values by element (`SparseMatrix::add_fixed`, C's `TSTALLOC` pointers).
//! Every load must assemble exactly the matrix an unbound (triplet) load
//! assembles, and the verification must not outlive a change of devices.
use ngspice_rs::primitives::numeric::exact_real_from_unsigned;
use std::path::Path;

use ngspice_rs::devices::{AnalysisMode, Circuit, IterationPhase, LoadRequest, ModelContext};
use ngspice_rs::maths::{SparseMatrix, Vector};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::source::parse_deck_text;

const CHAIN: &str = "vdd vdd 0 5\nvin n0 0 2\n\
    mn1 n1 n0 0 0 nm w=10u l=1u\nmp1 n1 n0 vdd vdd pm w=20u l=1u\n\
    mn2 n2 n1 0 0 nm w=10u l=1u\nmp2 n2 n1 vdd vdd pm w=20u l=1u\n\
    c1 n1 0 10f\n\
    .model nm nmos(level=1 vto=1 kp=5e-5 rd=10 rs=10)\n\
    .model pm pmos(level=1 vto=-1 kp=2.5e-5)";

fn circuit() -> Circuit {
    circuit_from(CHAIN)
}

fn circuit_from(deck: &str) -> Circuit {
    let netlist = Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("fixed.cir"),
            &format!("fixed stamps\n{deck}\n.end\n"),
        ))
        .unwrap();
    Circuit::from_netlist(&netlist).unwrap()
}

/// An iterate with every MOSFET conducting at a different bias (`mn1`
/// saturated, `mn2` linear), so no two devices stamp the same values.
fn bias(circuit: &Circuit) -> Vector {
    let mut x = Vector::from_slice(
        &(0..circuit.unknown_count())
            .map(|row| {
                0.01 * exact_real_from_unsigned(row)
                    .expect("fixture integer is exactly representable")
            })
            .collect::<Vec<_>>(),
    );
    for (name, volts) in [("vdd", 5.), ("n0", 2.), ("n1", 3.5), ("n2", 1.)] {
        let node = circuit.nodes().get(name).unwrap();
        let row = circuit.unknowns().node_row(node).unwrap();
        x.set(row, volts).unwrap();
    }
    x
}

/// Loads `circuit` at `x` into `matrix` and returns every entry's bits.
fn load(circuit: &Circuit, mut matrix: SparseMatrix, x: &Vector) -> Vec<u64> {
    let n = circuit.unknown_count();
    let history = circuit.state_history().unwrap();
    // MODEINITFLOAT: devices load at `x` (MODEINITJCT would give every
    // MOSFET the same starting voltages).
    let mut trial = history.trial_in(IterationPhase::Float, None).unwrap();
    circuit
        .load(
            &LoadRequest {
                mode: AnalysisMode::OperatingPoint,
                solution: x,
                model_context: &ModelContext::default(),
                integration: None,
                history: &history,
                forcing: None,
            },
            &mut matrix,
            &mut Vector::zeros(n),
            &mut trial,
        )
        .unwrap();
    (0..n)
        .flat_map(|row| (0..n).map(move |col| (row, col)))
        .map(|(row, col)| matrix.get(row, col).to_bits())
        .collect()
}

/// Checks several bound loads (recording, verifying, then by element)
/// against unbound loads, which never add by element.
fn assert_bound_loads_match(circuit: &Circuit, x: &Vector) {
    let n = circuit.unknown_count();
    let reference = load(circuit, SparseMatrix::new(n, n), x);
    assert!(reference.iter().any(|&bits| bits != 0));
    for pass in 0..4 {
        assert_eq!(
            load(circuit, circuit.new_matrix().unwrap(), x),
            reference,
            "bound load {pass}"
        );
    }
}

#[test]
fn loads_by_element_assemble_the_unbound_matrix() {
    let circuit = circuit();
    let x = bias(&circuit);
    assert_bound_loads_match(&circuit, &x);
}

#[test]
fn bsim3_fixed_batches_preserve_all_series_layouts_and_aliases() {
    let circuit = circuit_from(
        "vdd vdd 0 1.8\nvin n0 0 0.9\n\
        mn1 n1 n0 0 0 nm w=10u l=1u nrd=0 nrs=0\n\
        mp1 n1 n0 vdd vdd pm w=20u l=1u nrd=1 nrs=0\n\
        mn2 n2 n1 0 0 nm w=10u l=1u nrd=0 nrs=1\n\
        mp2 n2 n1 vdd vdd pm w=20u l=1u nrd=1 nrs=1\n\
        .model nm nmos(level=8 rsh=20)\n\
        .model pm pmos(level=8 rsh=20)",
    );
    let x = bias(&circuit);
    assert_bound_loads_match(&circuit, &x);
}

#[test]
fn replacing_devices_forgets_the_verified_batches() {
    let mut circuit = circuit();
    let x = bias(&circuit);
    assert_bound_loads_match(&circuit, &x);
    // Same element set and numbering, but each load position now holds the
    // other n-channel device, which stamps other elements.
    let position = |name: &str| {
        circuit
            .devices()
            .iter()
            .position(|device| device.name() == name)
            .unwrap()
    };
    let (first, second) = (position("mn1"), position("mn2"));
    circuit.swap_devices(first, second).unwrap();
    assert!(circuit.new_matrix().is_err());
    circuit.finalize().unwrap();
    assert_bound_loads_match(&circuit, &x);
}

#[test]
fn equal_size_foreign_bound_matrix_is_rejected_before_stamping() {
    let a = circuit();
    let b = circuit();
    let mut foreign = a.new_matrix().unwrap();
    let history = b.state_history().unwrap();
    let mut trial = history.trial();
    let mut rhs = Vector::zeros(b.unknown_count());
    let error = b
        .load(
            &LoadRequest {
                mode: AnalysisMode::OperatingPoint,
                solution: &bias(&b),
                model_context: &ModelContext::default(),
                integration: None,
                history: &history,
                forcing: None,
            },
            &mut foreign,
            &mut rhs,
            &mut trial,
        )
        .unwrap_err();
    assert!(
        error.to_string().contains("different finalized pattern"),
        "{error}"
    );
    assert!(trial.values().iter().all(|v| v.is_nan()));
}

#[test]
fn prepared_overlay_rebinding_clears_old_ordinals_and_preserves_base() {
    let circuit = circuit_from(
        "r1 a 0 2\nr2 b 0 4\nr3 c 0 8\n.model dm simetrix_diode_level1(is=0 rs=100)\nd1 d 0 dm",
    );
    let foreign = circuit_from("r1 a 0 2");
    let base = ModelContext::default();
    let first = base
        .with_resistor_override(circuit.resistor_override("r1", 16.).unwrap())
        .unwrap();
    let second = base
        .with_resistor_override(circuit.resistor_override("r2", 32.).unwrap())
        .unwrap();
    let invalid = base
        .with_resistor_override(foreign.resistor_override("r1", 64.).unwrap())
        .unwrap();
    let run = circuit.prepare_run();
    let history = circuit.state_history().unwrap();
    let n = circuit.unknown_count();
    let x = Vector::zeros(n);
    let mut trial = history.trial();
    let mut rhs = Vector::zeros(n);
    let mut matrix = circuit.new_matrix().unwrap();
    for (context, expected) in [
        (first, [0.0625_f64, 0.25, 0.125]),
        (second, [0.5, 0.03125, 0.125]),
        (base, [0.5, 0.25, 0.125]),
        (first, [0.0625_f64, 0.25, 0.125]),
        (second, [0.5, 0.03125, 0.125]),
    ] {
        let mut request = LoadRequest {
            mode: AnalysisMode::OperatingPoint,
            solution: &x,
            model_context: &invalid,
            integration: None,
            history: &history,
            forcing: None,
        };
        matrix.clear();
        rhs.clear();
        assert!(
            run.load(&request, &mut matrix, &mut rhs, &mut trial)
                .is_err()
        );
        request.model_context = &context;
        run.load(&request, &mut matrix, &mut rhs, &mut trial)
            .unwrap();
        for (name, value) in ["a", "b", "c"].into_iter().zip(expected) {
            let row = circuit
                .unknowns()
                .node_row(circuit.nodes().get(name).unwrap())
                .unwrap();
            assert_eq!(matrix.get(row, row).to_bits(), value.to_bits(), "{name}");
        }
        matrix = circuit.new_matrix().unwrap();
    }
}

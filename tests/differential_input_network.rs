//! Native input-network qualification against independent terminal admittance
//! equations, including supply excitation and isolation by cascaded buffers.
use std::{f64::consts::TAU, path::Path};

use ngspice_rs::{
    analysis::{AnalysisContext, AnalysisInput, Plot},
    devices::{
        Circuit, ControlledKind, ControlledSource, ElaborationLimits,
        code_model::{
            input_network::{DifferentialInputSpec, InputBufferPole, PreparedDifferentialInput},
            rational::LoadedVoltageSpec,
        },
    },
    netlist::{Parser, source::parse_deck_text},
    primitives::{AnalysisKind, Complex, NodeId, SpiceResult},
};

const ONE: Complex = Complex::real(1.);
const PHASE_SCALE: f64 = 1e6;
const POLE_CAP: f64 = 3e-6;
const RAIL_CAP: f64 = 1e-7;
const DIFF_CAP: f64 = 3e-7;

fn phase() -> LoadedVoltageSpec<'static> {
    LoadedVoltageSpec {
        transfer_numerator: &[1., 1.],
        impedance_numerator: &[12.5, 6., 1.],
        denominator: &[31.25, 17.5, 6., 1.],
        frequency_scale: PHASE_SCALE,
        initial: None,
    }
}

fn spec(phase_filter: bool, buffer: bool) -> DifferentialInputSpec<'static> {
    DifferentialInputSpec {
        compensation: phase_filter.then(phase),
        buffer: buffer.then_some(InputBufferPole {
            resistance: 1.,
            capacitance: POLE_CAP,
        }),
        rail_capacitance: [[RAIL_CAP; 2]; 2],
        differential_capacitance: DIFF_CAP,
        damping_scale: 1.,
    }
}

fn circuit(body: &str, material: &PreparedDifferentialInput) -> SpiceResult<Circuit> {
    let deck = Parser::new().parse_deck(&parse_deck_text(
        Path::new("input-network.cir"),
        &format!("input network\n{body}\n.end\n"),
    ))?;
    let mut c = Circuit::from_netlist(&deck)?;
    let inputs = ["plus", "minus"].map(|name| c.nodes().get(name).unwrap());
    let rails = ["dd", "ss"].map(|name| c.nodes().get(name).unwrap());
    let sense = material.bind(&mut c, "network", inputs, rails)?;
    for (name, terminal) in ["senseplus", "senseminus"].into_iter().zip(sense) {
        let out = c.add_node(name)?;
        c.add_device(Box::new(ControlledSource::voltage_controlled(
            format!("e{name}"),
            ControlledKind::Vcvs,
            [out, NodeId::GROUND],
            [terminal, rails[1]],
            1.,
        )?))?;
    }
    c.finalize()?;
    Ok(c)
}

fn run(
    c: &mut Circuit,
    kind: AnalysisKind,
    arguments: &[&str],
    context: &AnalysisContext,
) -> SpiceResult<Plot> {
    let mut input =
        AnalysisInput::with_arguments(kind, arguments.iter().copied().filter(|&arg| arg != "uic"));
    input.uic = arguments.contains(&"uic");
    input.resolve()?.run(c, context)
}

fn close(got: Complex, want: Complex) {
    let error = (got - want).magnitude();
    assert!(
        error <= 1e-11 + 2e-9 * want.magnitude(),
        "{got:?} != {want:?}; error {error:e}"
    );
}

fn at(plot: &Plot, name: &str, index: usize) -> Complex {
    plot.value(name, index)
        .unwrap_or_else(|| panic!("missing {name}"))
}

fn phase_responses(s: Complex) -> (Complex, Complex) {
    let x = s / Complex::real(PHASE_SCALE);
    let denominator =
        ((Complex::real(31.25) * x + Complex::real(17.5)) * x + Complex::real(6.)) * x + ONE;
    (
        (ONE + x) / denominator,
        ((Complex::real(12.5) * x + Complex::real(6.)) * x + ONE) / denominator,
    )
}

// Sum/difference diagonalization of the symmetric physical capacitance
// matrix, independently of the companion equations and internal topology.
fn expected(
    voltages: [Complex; 4],
    s: Complex,
    gmin: f64,
    phase_filter: bool,
    buffer: bool,
) -> ([Complex; 2], [Complex; 4]) {
    let [vp, vn, dd, ss] = voltages;
    let [vp, vn, dd] = [vp - ss, vn - ss, dd - ss];
    let (h, mut z) = if phase_filter {
        phase_responses(s)
    } else {
        (ONE, Complex::ZERO)
    };
    let pole = if buffer {
        // Independent buffer unloads the preceding phase stage.
        z = ONE;
        s * Complex::real(POLE_CAP)
    } else {
        Complex::ZERO
    };
    let y = s + Complex::real(gmin);
    let rail = y * Complex::real(RAIL_CAP);
    let diff = y * Complex::real(DIFF_CAP);
    let d = h * (vp - vn) / (ONE + z * (pole + Complex::real(2.) * (rail + diff)));
    let sum = (h * (vp + vn) + Complex::real(2.) * z * rail * dd)
        / (ONE + z * (pole + Complex::real(2.) * rail));
    let sense = [
        Complex::real(0.5) * (sum + d),
        Complex::real(0.5) * (sum - d),
    ];
    let upper = rail * (Complex::real(2.) * dd - sum);
    let currents = if phase_filter || buffer {
        // Isolated input drive, all input-network current returns via rails.
        [Complex::ZERO, Complex::ZERO, upper, -upper]
    } else {
        [
            rail * (Complex::real(2.) * vp - dd) + diff * d,
            rail * (Complex::real(2.) * vn - dd) - diff * d,
            upper,
            -rail * sum,
        ]
    };
    (sense, currents)
}

fn check_response(plot: &Plot, index: usize, sense: [Complex; 2], currents: [Complex; 4]) {
    for (name, expected) in ["v(senseplus)", "v(senseminus)"].into_iter().zip(sense) {
        close(at(plot, name, index), expected);
    }
    for (name, current) in ["i(vplus)", "i(vminus)", "i(vdd)", "i(vss)"]
        .into_iter()
        .zip(currents)
    {
        close(at(plot, name, index), -current);
    }
}

#[test]
fn all_input_topologies_match_complete_terminal_matrix() -> SpiceResult<()> {
    for phase_filter in [false, true] {
        for buffer in [false, true] {
            let material = PreparedDifferentialInput::prepare(spec(phase_filter, buffer))?;
            for basis in 0..4 {
                let dc = [1.2, -0.5, 3.3, -1.7];
                let ac = std::array::from_fn::<_, 4, _>(|index| f64::from(index == basis));
                let body = format!(
                    "vplus plus 0 dc {} ac {}\nvminus minus 0 dc {} ac {}\n\
                     vdd dd 0 dc {} ac {}\nvss ss 0 dc {} ac {}",
                    dc[0], ac[0], dc[1], ac[1], dc[2], ac[2], dc[3], ac[3],
                );
                let mut c = circuit(&body, &material)?;
                for gmin in [0., 1e-12, 1000.] {
                    let context = AnalysisContext {
                        gmin,
                        ..Default::default()
                    };
                    let op = run(&mut c, AnalysisKind::OperatingPoint, &[], &context)?;
                    let (sense, currents) = expected(
                        dc.map(Complex::real),
                        Complex::ZERO,
                        gmin,
                        phase_filter,
                        buffer,
                    );
                    check_response(&op, 0, sense, currents);
                    let ac_plot = run(
                        &mut c,
                        AnalysisKind::Ac,
                        &["dec", "4", "100", "100meg"],
                        &context,
                    )?;
                    for index in 0..ac_plot.point_count() {
                        let s = Complex::imaginary(TAU * at(&ac_plot, "frequency", index).re);
                        let (sense, currents) =
                            expected(ac.map(Complex::real), s, gmin, phase_filter, buffer);
                        check_response(&ac_plot, index, sense, currents);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn physical_capacitance_matrix_supports_independent_rail_values() -> SpiceResult<()> {
    // Independent asymmetric physical ports; solve the exact 2x2 nodal
    // admittance system rather than assuming common/differential separation.
    let mut input = spec(true, true);
    input.rail_capacitance = [[2e-8, 3e-8], [5e-8, 7e-8]];
    input.differential_capacitance = 11e-8;
    input.damping_scale = 3.;
    let material = PreparedDifferentialInput::prepare(input)?;
    let mut c = circuit(
        "vplus plus 0 dc 1 ac 1\nvminus minus 0 dc -1 ac 2\n\
         vdd dd 0 dc 3 ac 3\nvss ss 0 dc -2 ac 4",
        &material,
    )?;
    let context = AnalysisContext {
        gmin: 1e4,
        ..Default::default()
    };
    let plot = run(
        &mut c,
        AnalysisKind::Ac,
        &["dec", "8", "1", "100meg"],
        &context,
    )?;
    for index in 0..plot.point_count() {
        let s = Complex::imaginary(TAU * at(&plot, "frequency", index).re);
        let y = s + Complex::real(input.damping_scale * context.gmin);
        let [[pt, pb], [nt, nb]] = input
            .rail_capacitance
            .map(|row| row.map(|cap| Complex::real(cap) * y));
        let diff = Complex::real(input.differential_capacitance) * y;
        let pole = s * Complex::real(POLE_CAP);
        let a = ONE + pole + pt + pb + diff;
        let b = ONE + pole + nt + nb + diff;
        let h = phase_responses(s).0;
        // Inputs relative to VSS are -3/-2, supply span is -1.
        let u = Complex::real(-3.) * h - pt;
        let v = Complex::real(-2.) * h - nt;
        let determinant = a * b - diff * diff;
        let vp = (b * u + diff * v) / determinant;
        let vn = (a * v + diff * u) / determinant;
        let upper = -pt * (ONE + vp) - nt * (ONE + vn);
        check_response(
            &plot,
            index,
            [vp, vn],
            [Complex::ZERO, Complex::ZERO, upper, -upper],
        );
    }
    Ok(())
}

#[test]
fn buffered_differential_ramp_uses_physical_charge_and_configured_damping() -> SpiceResult<()> {
    let material = PreparedDifferentialInput::prepare(spec(false, true))?;
    let mut c = circuit(
        "vplus plus 0 pwl(0 0 1u 0.5 50u 0.5)\n\
         vminus minus 0 pwl(0 0 1u -0.5 50u -0.5)\nvdd dd 0 0\nvss ss 0 0",
        &material,
    )?;
    let context = AnalysisContext {
        gmin: 1e4,
        ..Default::default()
    };
    let physical = 2. * (RAIL_CAP + DIFF_CAP);
    let decay = 1. + context.gmin * physical;
    let tau = (POLE_CAP + physical) / decay;
    let ramp = 1e-6;
    let integral = |t: f64| {
        if t <= 0. {
            0.
        } else {
            (t + tau * (-t / tau).exp_m1()) / decay
        }
    };
    for method in ["method=trap", "method=gear"] {
        let plot = run(
            &mut c,
            AnalysisKind::Transient,
            &["10n", "50u", "0", "10n", method],
            &context,
        )?;
        assert!(plot.point_count() > 1000);
        for index in 0..plot.point_count() {
            let t = at(&plot, "time", index).re;
            let differential = (integral(t) - integral(t - ramp)) / ramp;
            for (name, sign) in [("v(senseplus)", 0.5), ("v(senseminus)", -0.5)] {
                let actual = at(&plot, name, index).re;
                assert!(
                    (actual - sign * differential).abs() <= 2e-5,
                    "{method}: t={t:e} {actual:e}"
                );
            }
            for name in ["i(vplus)", "i(vminus)", "i(vdd)", "i(vss)"] {
                close(at(&plot, name, index), Complex::ZERO);
            }
        }
    }
    Ok(())
}

#[test]
fn generated_input_network_is_noiseless_and_transactional() -> SpiceResult<()> {
    for phase_filter in [false, true] {
        for buffer in [false, true] {
            let material = PreparedDifferentialInput::prepare(spec(phase_filter, buffer))?;
            let mut c = circuit(
                "vplus plus 0 dc 1 ac 1\nvminus minus 0 0\nvdd dd 0 3\nvss ss 0 -2",
                &material,
            )?;
            let plot = run(
                &mut c,
                AnalysisKind::Noise,
                &["v(senseplus)", "vplus", "lin", "2", "100", "200"],
                &AnalysisContext::default(),
            )?;
            for index in 0..plot.point_count() {
                close(at(&plot, "onoise_spectrum", index), Complex::ZERO);
                close(at(&plot, "inoise_spectrum", index), Complex::ZERO);
            }
        }
    }
    let material = PreparedDifferentialInput::prepare(spec(true, true))?;
    let mut c = Circuit::with_elaboration_limits(ElaborationLimits {
        devices: 3,
        ..Default::default()
    });
    let plus = c.add_node("plus")?;
    let minus = c.add_node("minus")?;
    let before = c.nodes().len();
    assert!(
        material
            .bind(&mut c, "network", [plus, minus], [NodeId::GROUND; 2])
            .is_err()
    );
    assert_eq!(c.nodes().len(), before);
    assert!(c.devices().is_empty());

    let mut c = Circuit::new();
    let plus = c.add_node("plus")?;
    let minus = c.add_node("minus")?;
    c.add_node("network#buffer1")?;
    let before = c.nodes().len();
    assert!(
        material
            .bind(&mut c, "network", [plus, minus], [NodeId::GROUND; 2])
            .is_err()
    );
    assert_eq!(c.nodes().len(), before);
    assert!(c.devices().is_empty());

    let empty = PreparedDifferentialInput::prepare(DifferentialInputSpec {
        compensation: None,
        buffer: None,
        rail_capacitance: [[0.; 2]; 2],
        differential_capacitance: 0.,
        damping_scale: 1.,
    })?;
    assert_eq!(
        empty.bind(&mut c, "empty", [plus, minus], [NodeId::GROUND; 2])?,
        [plus, minus]
    );
    assert_eq!(c.nodes().len(), before);
    assert!(c.devices().is_empty());
    Ok(())
}

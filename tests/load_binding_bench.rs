//! Whole-load performance qualification of finalized state and device views.

use ngspice_conformance::arithmetic as oracle_math;

use std::{fmt::Write as _, hint::black_box, path::Path, time::Instant};

use ngspice_rs::{
    devices::{AnalysisMode, Circuit, Forcing, Limit, LoadRequest, ModelContext, TransientTiming},
    maths::{IntegrationMethod, StepHistory, Vector},
    netlist::{Parser, source::parse_deck_text},
};

#[expect(
    clippy::too_many_lines,
    reason = "the benchmark measures identical load requests on baseline and bound paths with the same state and timing"
)]
fn benchmark(family: &str, count: usize, iterations: u32, transient: bool) {
    let mut deck = String::from("finalized load workload\nvdd vdd 0 1.8\nvin in 0 .65\n");
    for i in 0..count {
        writeln!(deck, "r{i} vdd n{i} 1k").unwrap();
        match family {
            "passive" | "overlay" | "overlay_sweep" => {
                writeln!(deck, "g{i} n{i} 0 in 0 1m").unwrap();
            }
            "diode" | "prepared" => writeln!(deck, "d{i} n{i} 0 dm").unwrap(),
            "bsim" => writeln!(deck, "m{i} n{i} in 0 0 nm w=10u l=1u").unwrap(),
            _ => unreachable!(),
        }
        // Include physical storage even in the stateless-dominated case.
        if i % 16 == 0 {
            writeln!(deck, "c{i} n{i} 0 10p").unwrap();
        }
    }
    match family {
        "diode" => deck.push_str(".model dm D(IS=1p CJO=100p TT=20n RS=10)\n"),
        "prepared" => {
            deck.push_str(".model dm simetrix_diode_level1(IS=1p CJO=100p TT=20n RS=10)\n");
        }
        "bsim" => deck.push_str(".model nm nmos(level=8 vth0=.5 rsh=20)\n"),
        _ => {}
    }
    deck.push_str(".end\n");
    let netlist = Parser::new()
        .parse_deck(&parse_deck_text(Path::new("load-binding.cir"), &deck))
        .unwrap();
    let circuit = Circuit::from_netlist(&netlist).unwrap();
    let n = circuit.unknown_count();
    let solution = Vector::from_slice(
        &(0..n)
            .map(|row| {
                oracle_math::add_product(
                    0.1,
                    0.01,
                    oracle_math::exact_integer(row % 31).expect("reference integer fits binary64"),
                )
            })
            .collect::<Vec<_>>(),
    );
    let mut model = ModelContext::default();
    if family.starts_with("overlay") {
        for i in (0..count)
            .step_by(64)
            .take(ngspice_rs::devices::MAX_RESISTOR_OVERRIDES)
        {
            model = model
                .with_resistor_override(circuit.resistor_override(&format!("r{i}"), 1500.).unwrap())
                .unwrap();
        }
    }
    let alternate = ModelContext::default()
        .with_resistor_override(circuit.resistor_override("r1", 2500.).unwrap())
        .unwrap();
    let unmodified = ModelContext::default();
    let run = circuit.prepare_run();
    let mut history = circuit.state_history().unwrap();
    let mut matrix = circuit.new_matrix().unwrap();
    let mut rhs = Vector::zeros(n);
    let mut trial = history.trial();
    run.load(
        &LoadRequest {
            mode: AnalysisMode::OperatingPoint,
            solution: &solution,
            model_context: &model,
            integration: None,
            history: &history,
            forcing: None,
        },
        &mut matrix,
        &mut rhs,
        &mut trial,
    )
    .unwrap();
    history.initialize(trial).unwrap();
    let mut steps = StepHistory::new();
    let method = IntegrationMethod::Gear { order: 6 };
    for _ in 0..6 {
        let step = steps.trial(method, 1, 1e-9, 0.5).unwrap();
        steps.accept(&step);
    }
    let integration = steps.trial(method, 6, 1e-9, 0.5).unwrap();
    let request = LoadRequest {
        mode: if transient {
            AnalysisMode::Transient {
                time: 7e-9,
                dt: 1e-9,
            }
        } else {
            AnalysisMode::OperatingPoint
        },
        solution: &solution,
        model_context: &model,
        integration: transient.then_some(&integration),
        history: &history,
        forcing: transient.then_some(Forcing {
            limit: Limit::Right,
            timing: TransientTiming::new(1e-9, 1e-6, 1e-9).unwrap(),
        }),
    };
    let mut trial = history.trial();
    let mut matrix = circuit.new_matrix().unwrap();
    for _ in 0..3 {
        matrix.clear();
        rhs.clear();
        run.load(&request, &mut matrix, &mut rhs, &mut trial)
            .unwrap();
    }
    let start = Instant::now();
    for i in 0..iterations {
        matrix.clear();
        rhs.clear();
        let context = if family == "overlay_sweep" {
            match i % 4 {
                0 | 3 => &model,
                1 => &alternate,
                _ => &unmodified,
            }
        } else {
            &model
        };
        let active = LoadRequest {
            model_context: context,
            ..request
        };
        run.load(black_box(&active), &mut matrix, &mut rhs, &mut trial)
            .unwrap();
        black_box((&matrix, &rhs, &trial));
    }
    let elapsed = start.elapsed().as_nanos();
    let signature = matrix
        .triplets()
        .iter()
        .map(|t| t.value)
        .chain(rhs.as_slice().iter().copied())
        .chain(trial.values().iter().copied())
        .fold(0_u64, |sum, value| sum.rotate_left(7) ^ value.to_bits());
    println!(
        "load_binding family={family} transient={transient} devices={} states={} accepted={} iterations={iterations} elapsed_ns={elapsed} digest={signature:016x}",
        circuit.device_count(),
        circuit.state_len(),
        history.depth()
    );
}

#[test]
#[ignore = "opt-in finalized passive load benchmark"]
fn passive() {
    benchmark("passive", 512, 2048, false);
}
#[test]
#[ignore = "opt-in sparse candidate overlay load benchmark"]
fn overlay() {
    benchmark("overlay", 512, 2048, false);
}
#[test]
#[ignore = "opt-in native diode load benchmark"]
fn diode() {
    benchmark("diode", 128, 1024, false);
}
#[test]
#[ignore = "opt-in BSIM load benchmark"]
fn bsim() {
    benchmark("bsim", 128, 512, false);
}
#[test]
#[ignore = "opt-in prepared diode load benchmark"]
fn prepared() {
    benchmark("prepared", 128, 1024, false);
}

#[test]
#[ignore = "opt-in Gear-6 native diode whole-load benchmark"]
fn diode_gear() {
    benchmark("diode", 128, 1024, true);
}
#[test]
#[ignore = "opt-in Gear-6 BSIM whole-load benchmark"]
fn bsim_gear() {
    benchmark("bsim", 128, 512, true);
}
#[test]
#[ignore = "opt-in Gear-6 prepared diode whole-load benchmark"]
fn prepared_gear() {
    benchmark("prepared", 128, 1024, true);
}

#[test]
#[ignore = "opt-in changing sparse overlays during a load sweep"]
fn overlay_sweep() {
    benchmark("overlay_sweep", 512, 2048, false);
}

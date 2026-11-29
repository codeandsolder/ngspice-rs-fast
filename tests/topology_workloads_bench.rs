//! Opt-in preparation workloads for indexed dependency and topology changes.
//! Both baseline and candidate use the same public simulation interfaces.
use std::fmt::Write as _;
use std::hint::black_box;
use std::path::Path;
use std::time::Instant;

use ngspice_rs::analysis::RunConfig;
use ngspice_rs::analysis::optimization::parameters::{CandidateTopology, CircuitParameterPlan};
use ngspice_rs::netlist::ast::Netlist;
use ngspice_rs::netlist::eval::{EvalBudget, ParamScope};
use ngspice_rs::netlist::{Parser, source::parse_deck_text};

fn parse(text: &str) -> Netlist {
    Parser::new()
        .parse_deck(&parse_deck_text(Path::new("topology-bench.cir"), text))
        .unwrap()
}

fn measure(name: &str, size: usize, repeats: u32, mut operation: impl FnMut() -> u64) {
    let expected = operation();
    for sample in 0..5 {
        let start = Instant::now();
        for _ in 0..repeats {
            assert_eq!(black_box(operation()), expected);
        }
        let elapsed = start.elapsed().as_secs_f64() * 1e9 / f64::from(repeats);
        println!(
            "workload={name},size={size},sample={sample},ns={elapsed:.3},signature={expected:016x}"
        );
    }
}

fn parameter_deck(size: usize) -> Netlist {
    let mut text = String::from("Irregular parameter DAG\n");
    for i in (1..size).rev() {
        // Forward references, two prerequisites, repeated references, and a
        // varying level depth. Exact binary fractions avoid unrelated rounding.
        writeln!(
            text,
            ".param p{i}={{0.25*p{}+0.25*p{}+0.25*p{}+0.25*{}}}",
            i - 1,
            i / 2,
            i - 1,
            i % 7
        )
        .unwrap();
    }
    text.push_str(".param p0=1\n.end\n");
    parse(&text)
}

fn parameter_signature(source: &Netlist) -> u64 {
    let scope = ParamScope::root(black_box(&source.params)).unwrap();
    let mut signature = 0_u64;
    for entry in scope.entries() {
        signature = signature.rotate_left(5) ^ scope.get(&entry.name).unwrap().to_bits();
    }
    signature
}

#[test]
#[ignore = "opt-in preparation performance comparison"]
fn parameter_graphs() {
    for (size, repeats) in [(16, 500), (512, 30), (8192, 4)] {
        let deck = parameter_deck(size);
        measure("parameter_graph", size, repeats, || {
            parameter_signature(&deck)
        });
    }
}

fn hierarchy(size: usize) -> Netlist {
    let mut text = String::from(
        "Hierarchical resistor network\n.param drive=2 base=1k\n\
         .subckt leaf a b params: ratio=2\n.param local={base*ratio}\n\
         .func twice(x) {x*2}\nr1 a b {twice(local)}\n.ends leaf\n\
         .subckt stage a b\nx1 a mid leaf params: ratio=3\n\
         x2 mid b leaf\n.ends stage\nv1 in 0 {drive}\n",
    );
    for index in 0..size {
        writeln!(text, "x{index} in 0 stage").unwrap();
        // Unused definitions are not expanded. Their dependencies are still
        // indexed for canonical first-definition name resolution.
        writeln!(text, ".subckt spare{index} a b\nx1 a b leaf\n.ends").unwrap();
    }
    text.push_str(".op\n.end\n");
    parse(&text)
}

fn preparation_signature(source: &Netlist) -> u64 {
    let config = RunConfig::from_netlist(black_box(source)).unwrap();
    let circuit = config.circuit(source).unwrap();
    let mut signature = circuit.device_count() as u64;
    signature = signature.rotate_left(17) ^ circuit.unknown_count() as u64;
    signature.rotate_left(17) ^ circuit.matrix_pattern().unwrap().len() as u64
}

#[test]
#[ignore = "opt-in preparation performance comparison"]
fn hierarchical_preparation() {
    for (size, repeats) in [(8, 100), (128, 12), (1024, 2)] {
        let source = hierarchy(size);
        measure("hierarchical_prepare", size, repeats, || {
            preparation_signature(&source)
        });
    }
}

#[test]
#[ignore = "opt-in preparation performance comparison"]
fn conformance_deck_preparation() {
    for (name, text) in [
        (
            "function_deck",
            include_str!("../conformance/netlists/func_quotes.cir"),
        ),
        (
            "subcircuit_deck",
            include_str!("../conformance/netlists/subckt_divider.cir"),
        ),
        (
            "bjt_latch_deck",
            include_str!("../conformance/netlists/m7_ic_bjt_flipflop_tran.cir"),
        ),
        (
            "transformer_deck",
            include_str!("../conformance/netlists/transformer_ic_uic_tran.cir"),
        ),
    ] {
        let source = parse(text);
        measure(name, source.devices.len(), 100, || {
            preparation_signature(&source)
        });
    }
}

fn flat_candidate(size: usize) -> Netlist {
    let mut text = String::from("Flat parameter plan\n.param base=1k drive=2\nv1 in 0 {drive}\n");
    for index in 0..size {
        writeln!(text, "r{index} in 0 {{base*{}}}", 1 + index % 7).unwrap();
    }
    text.push_str(".op\n.end\n");
    parse(&text)
}

fn candidate_updates(
    source: Netlist,
    size: usize,
    name: &str,
    topology: CandidateTopology,
    repeats: u32,
) {
    let plan = CircuitParameterPlan::new(source, &["base"]).unwrap();
    let mut session = plan.session().unwrap();
    measure(name, size, repeats, || {
        let mut signature = 0_u64;
        for value in [1001., 1500., 1200., 1000.] {
            session
                .update(&[value], &mut EvalBudget::default())
                .unwrap();
            assert_eq!(session.topology(), topology);
            signature = signature.rotate_left(7)
                ^ session
                    .config()
                    .params()
                    .unwrap()
                    .get("base")
                    .unwrap()
                    .to_bits()
                ^ session.circuit().device_count() as u64;
            black_box(session.circuit());
        }
        signature
    });
}

#[test]
#[ignore = "opt-in repeated candidate throughput comparison"]
fn repeated_candidate_preparation() {
    for (size, repeats) in [(16, 50), (512, 10)] {
        candidate_updates(
            flat_candidate(size),
            size,
            "candidate_reused",
            CandidateTopology::Reused,
            repeats,
        );
        candidate_updates(
            hierarchy(size),
            size,
            "candidate_rebuilt",
            CandidateTopology::Rebuilt,
            repeats / 5,
        );
    }
}

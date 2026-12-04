//! Opt-in end-to-end physical derivative-array transient workloads.
//! Keep the nonlinear storage and the high-index derivative constraints in
//! the same circuit; compare exact plot fingerprints and DHAT allocation counts.
use ngspice_rs::analysis::RunConfig;
use ngspice_rs::netlist::{Parser, source::parse_deck_text};
use ngspice_rs::primitives::{SpiceError, SpiceResult};
use std::{fmt::Write as _, path::Path, time::Instant};

fn workload(branches: u32, derivatives: u32) -> SpiceResult<()> {
    let mut deck =
        String::from("physical derivative-array workspace\n.model dm d(is=1e-18 n=2 cjo=1p)\n");
    let append_error = |error: std::fmt::Error| SpiceError::circuit(error.to_string());
    for branch in 0..branches {
        writeln!(deck, "c{branch} a{branch} 0 c={{1u*(1+v(a{branch}))}} ic=0.4\nr{branch} a{branch} 0 1k\nd{branch} a{branch} 0 dm\nb{branch} a{branch} 0 i={{1u*tanh(v(a{branch}))}}")
            .map_err(append_error)?;
        let mut previous = format!("a{branch}");
        for degree in 0..derivatives {
            let node = format!("x{branch}_{degree}");
            writeln!(
                deck,
                "bx{branch}_{degree} {node} 0 v={{1m*ddt(v({previous}))}}"
            )
            .map_err(append_error)?;
            previous = node;
        }
        writeln!(deck, "rx{branch} {previous} 0 1k").map_err(append_error)?;
    }
    deck.push_str(".options method=trap reltol=1e-8 vntol=1n\n.tran 1u 20u 0 1u uic\n.end\n");
    let netlist =
        Parser::new().parse_deck(&parse_deck_text(Path::new("array-workspace.cir"), &deck))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    let request = config.plan_for(&netlist.analyses[0])?;
    let started = Instant::now();
    let plot = request.run(&mut circuit, &config.context())?;
    let elapsed = started.elapsed();
    if plot.point_count() < 20
        || plot
            .cells()
            .iter()
            .any(|cell| !cell.re.is_finite() || !cell.im.is_finite())
    {
        return Err(SpiceError::circuit(
            "incomplete derivative-array benchmark transient",
        ));
    }
    let hash = plot
        .cells()
        .iter()
        .flat_map(|cell| [cell.re.to_bits(), cell.im.to_bits()])
        .fold(0xcbf2_9ce4_8422_2325_u64, |hash, bits| {
            (hash ^ bits).wrapping_mul(0x0000_0100_0000_01b3)
        });
    println!(
        "derivative-array branches={branches} derivatives={derivatives} points={} elapsed_us={} fingerprint={hash:016x}",
        plot.point_count(),
        elapsed.as_micros()
    );
    Ok(())
}

#[test]
#[ignore = "opt-in coupled nonlinear derivative-array throughput and DHAT workload"]
fn mixed_low_order_derivative_array() -> SpiceResult<()> {
    workload(4, 2)
}

#[test]
#[ignore = "opt-in coupled nonlinear derivative-array throughput and DHAT workload"]
fn mixed_high_order_derivative_array() -> SpiceResult<()> {
    workload(2, 4)
}

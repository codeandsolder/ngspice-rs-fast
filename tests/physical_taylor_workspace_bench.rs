//! Whole physical Taylor assembly workloads, separate from scalar Newton
//! loading. Run the ignored tests natively for throughput and under DHAT
//! for allocation attribution. Fingerprints include every ordered stamp.

use ngspice_rs::analysis::RunConfig;
use ngspice_rs::devices::physical_dae::PhysicalDaeTaylor;
use ngspice_rs::devices::{Limit, ModelContext, TransientTiming};
use ngspice_rs::maths::Vector;
use ngspice_rs::netlist::{Parser, source::parse_deck_text};
use ngspice_rs::primitives::{Real, SpiceError, SpiceResult};
use std::fmt::Write;
use std::hint::black_box;
use std::path::Path;
use std::time::Instant;

fn deck_text(count: u32) -> SpiceResult<String> {
    let mut deck = String::from(
        "physical Taylor workspace benchmark\nvin in 0 sin(0.3 0.05 1000)\n\
         .model dm d(is=1e-14 n=1 cjo=1p vj=.7 m=.4)\n",
    );
    for device in 0..count {
        writeln!(
            deck,
            "r{device} out{device} 0 1k\n\
             c{device} out{device} 0 10p\n\
             d{device} out{device} 0 dm\n\
             b{device} out{device} 0 i={{1m*(v(in)>0 ? exp(v(in)/2)+sin(v(in))+tanh(v(out{device}))+sqrt(1+v(out{device})^2) : log(1-v(in)))}}"
        )
        .map_err(|error| SpiceError::circuit(error.to_string()))?;
    }
    deck.push_str(".end\n");
    Ok(deck)
}

fn state(width: usize, order: usize) -> Vec<Vector> {
    (0..=order)
        .zip(0_u32..)
        .map(|(_, degree)| {
            let mut vector = Vector::zeros(width);
            for (value, index) in vector.as_mut_slice().iter_mut().zip(0_u32..) {
                let pattern = Real::from(index % 7);
                *value = match degree {
                    0 => 0.03_f64.mul_add(pattern, 0.25),
                    1 => 1e-4_f64.mul_add(pattern, 1e-3),
                    _ => 0.,
                };
            }
            vector
        })
        .collect()
}

fn fingerprint(point: &PhysicalDaeTaylor) -> u64 {
    let mut hash = 0xcbf2_9ce4_8422_2325_u64;
    let mut add = |bits: u64| hash = (hash ^ bits).wrapping_mul(0x0000_0100_0000_01b3);
    for vector in point.residual.iter().chain(&point.charge) {
        for &value in vector.as_slice() {
            add(value.to_bits());
        }
    }
    for matrix in point.conductance.iter().chain(&point.capacitance) {
        for term in matrix.triplets() {
            add(u64::try_from(term.row).unwrap_or(u64::MAX));
            add(u64::try_from(term.col).unwrap_or(u64::MAX));
            add(term.value.to_bits());
        }
    }
    hash
}

fn workload(count: u32, order: usize, repeats: usize) -> SpiceResult<()> {
    let deck = parse_deck_text(Path::new("physical-workspace.cir"), &deck_text(count)?);
    let netlist = Parser::new().parse_deck(&deck)?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    circuit.finalize()?;
    let run = circuit.prepare_run();
    let model = ModelContext::default();
    let timing = TransientTiming::new(1e-6, 1e-3, 1e-6)?;
    let dae = run.prepare_physical_dae(&model, timing)?;
    let germ = state(dae.unknown_count(), order);
    let time = 0.1e-3;
    let scale = 1e-6;
    let mut expected = [0; 2];
    let sides = [Limit::Right, Limit::Left];
    for (hash, limit) in expected.iter_mut().zip(sides) {
        let point = dae.evaluate_taylor(&germ, time, scale, limit)?;
        *hash = fingerprint(&point);
    }
    let started = Instant::now();
    for index in 0..repeats {
        black_box(dae.evaluate_taylor(
            black_box(&germ),
            time,
            scale,
            sides[index % sides.len()],
        )?);
    }
    let elapsed = started.elapsed();
    let mut actual = [0; 2];
    for (hash, limit) in actual.iter_mut().zip(sides) {
        *hash = fingerprint(&dae.evaluate_taylor(&germ, time, scale, limit)?);
    }
    if actual != expected {
        return Err(SpiceError::circuit(
            "physical Taylor workspace retained obsolete coefficient state",
        ));
    }
    println!(
        "physical-taylor devices={} order={order} repeats={repeats} elapsed_us={} right={:016x} left={:016x}",
        2 * count,
        elapsed.as_micros(),
        actual[0],
        actual[1],
    );
    Ok(())
}

#[test]
#[ignore = "opt-in whole physical Taylor throughput and DHAT allocation workload"]
fn low_order_physical_taylor_workload() -> SpiceResult<()> {
    workload(32, 2, 128)
}

#[test]
#[ignore = "opt-in whole physical Taylor throughput and DHAT allocation workload"]
fn high_order_physical_taylor_workload() -> SpiceResult<()> {
    workload(8, 16, 16)?;
    workload(8, 64, 4)
}

/// Holding another evaluated point must never alias the idle workspace.
/// Shrinking and regrowing the order must not resurrect stale coefficients.
#[test]
fn physical_points_are_independent_across_reuse_and_order_changes() -> SpiceResult<()> {
    let deck = parse_deck_text(Path::new("workspace-reuse.cir"), &deck_text(2)?);
    let netlist = Parser::new().parse_deck(&deck)?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    circuit.finalize()?;
    let run = circuit.prepare_run();
    let model = ModelContext::default();
    let timing = TransientTiming::new(1e-6, 1e-3, 1e-6)?;
    let dae = run.prepare_physical_dae(&model, timing)?;
    let first = dae.evaluate_taylor(&state(dae.unknown_count(), 2), 0., 1e-6, Limit::Right)?;
    let first_hash = fingerprint(&first);
    for (order, limit) in [
        (64, Limit::Left),
        (1, Limit::Right),
        (16, Limit::Left),
        (3, Limit::Right),
        (64, Limit::Right),
    ] {
        let germ = state(dae.unknown_count(), order);
        let reference = circuit.prepare_run();
        let fresh = reference.prepare_physical_dae(&model, timing)?;
        let expected = fresh.evaluate_taylor(&germ, 0., 1e-6, limit)?;
        let actual = dae.evaluate_taylor(&germ, 0., 1e-6, limit)?;
        assert_eq!(fingerprint(&actual), fingerprint(&expected));
        assert_eq!(fingerprint(&first), first_hash);
        assert!(dae.evaluate_taylor(&germ, 0., -1e-6, limit).is_err());
    }
    Ok(())
}

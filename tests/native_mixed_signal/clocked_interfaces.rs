//! Independent clocked analog/digital interface qualification.

use ngspice_rs::{
    analysis::Plot,
    primitives::{AnalysisKind, SpiceResult},
};

use super::{circuit, run};

fn physical_deck(stride: u32, durations: &str) -> String {
    format!(
        "v1 1 0 PWL(0 0 10.1ns 0 20.1ns 5 30.1ns 5 40.1ns 0 50ns 0)\n\
         v2 3 0 5\nr1 2 0 1k\n\
         a1 %d[d] %d q gate\n\
         .model gate preprocess_logic_event(operation=25 delay_grid_frequency=1e9 strength_paths=[41 41 41] override_margin=8 zero_rank_competes=1 output_capacitance=0 input_capacitance=[0] inverted=[0] load_resistance=[50 50 250000] delay_paths=[1e-9 1e-9] inertial=1)\n\
         a2 %vd(1 0) %d d receiver\n\
         .model receiver preprocess_logic_range(ranges=[-1 1.5 0 41 2.5 6 1 41] gap_drive=[2 41] sample_frequency=1e9 sample_stride={stride} override_margin=8 zero_rank_competes=1 output_capacitance=0)\n\
         rin 1 0 30k\ncin 1 0 2p\n\
         a3 %d q %gd(2 0) low\n\
         .model low preprocess_logic_conductance(conductance_by_state=[0 1e-1 1 1e-6 2 1e-2 3 1e-2 4 1e-1 5 1e-6] resistance_duration=[{durations}] resistance_geometric=1 resistance_clock_frequency=1e9 input_capacitance=0)\n\
         clow 2 0 1p\n\
         a4 %d q %gd(2 3) high\n\
         .model high preprocess_logic_conductance(conductance_by_state=[0 1e-6 1 5e-2 2 1e-2 3 5e-2 4 1e-2 5 1e-6] resistance_duration=[{durations}] resistance_geometric=1 resistance_clock_frequency=1e9)\n\
         chigh 2 3 2p"
    )
}

fn interpolate(plot: &Plot, times: &[f64], name: &str, time: f64) -> f64 {
    let index = times.partition_point(|&at| at < time);
    let value = |index| plot.value(name, index).unwrap().re;
    if index == 0 {
        return value(0);
    }
    if index == times.len() {
        return value(index - 1);
    }
    let before = value(index - 1);
    let fraction = (time - times[index - 1]) / (times[index] - times[index - 1]);
    (value(index) - before).mul_add(fraction, before)
}

#[track_caller]
fn within(actual: f64, expected: f64, tolerance: f64, context: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{context}: {actual:.17e} vs {expected:.17e} (tolerance {tolerance:e})"
    );
}

// The independent input branch is exactly a 30 kohm resistor and 2 pF
// capacitor. On each open PWL segment the source current is analytic.
// At the four slope discontinuities both one-sided currents are physical;
// a reference reporting interpolation can lie between them.
fn check_input(index: u32, actual: f64, reference: f64) {
    let voltage = match index {
        0..=101 | 401.. => 0.,
        102..=200 => f64::from(index - 101) * 0.05,
        201..=301 => 5.,
        _ => f64::from(401 - index) * 0.05,
    };
    let dc = -voltage / 30_000.;
    let limits = match index {
        101 | 201 => (dc - 1e-3, dc),
        301 | 401 => (dc, dc + 1e-3),
        102..=200 => (dc - 1e-3, dc - 1e-3),
        302..=400 => (dc + 1e-3, dc + 1e-3),
        _ => (dc, dc),
    };
    for current in [actual, reference] {
        assert!(
            (limits.0 - 1e-9..=limits.1 + 1e-9).contains(&current),
            "input KCL sample {index}: {current:e} not within {limits:?}"
        );
    }
    if !matches!(index, 101 | 201 | 301 | 401) {
        within(actual, reference, 1e-9, "smooth input current");
    }
}

fn qualify(stride: u32, durations: &str, fixture: &str) -> SpiceResult<()> {
    let mut circuit = circuit(&physical_deck(stride, durations))?;
    let plot = run(
        &mut circuit,
        AnalysisKind::Transient,
        &["0.1ns", "50ns", "0", "0.001ns"],
    )?;
    let times = (0..plot.point_count())
        .map(|index| plot.value("time", index).unwrap().re)
        .collect::<Vec<_>>();
    // The test deck's distinct physical boundaries are far apart compared
    // with its 1 ps maximum step. No rounding-induced femtosecond slivers.
    assert!(
        times.windows(2).all(|pair| pair[1] - pair[0] >= 1e-15),
        "spurious integration step for sample stride {stride}"
    );
    let mut checked = 0_u32;
    for line in fixture.lines().skip(1) {
        let mut fields = line.split(',');
        let [time, vin, vout, current] =
            std::array::from_fn(|_| fields.next().unwrap().parse::<f64>().unwrap());
        if time > 50e-9 {
            // The vendor prints one extra terminal row at 50.000001 ns.
            // Retain it in the source fixture, but do not extrapolate native time.
            assert_eq!(checked, 501);
            break;
        }
        within(time, f64::from(checked) * 1e-10, 1e-19, "reference grid");
        within(interpolate(&plot, &times, "v(1)", time), vin, 2e-6, "input");
        // Independent 0.1/0.05 ps vendor refinement differed by at most
        // 0.689 mV; native 1/0.1 ps refinement differed by 6.2 uV.
        within(
            interpolate(&plot, &times, "v(2)", time),
            vout,
            0.8e-3,
            "output",
        );
        check_input(checked, interpolate(&plot, &times, "i(v1)", time), current);
        checked += 1;
    }
    assert_eq!(checked, 501);
    Ok(())
}

#[test]
fn explicit_clocked_interfaces_match_independent_physical_waveforms() -> SpiceResult<()> {
    qualify(
        1,
        "2e-9 3.0000000000000004e-9 1e-9 1e-9 1e-9 1e-9",
        include_str!("../fixtures/native-logic/explicit-interface-clock-1.csv"),
    )?;
    qualify(
        3,
        "2.25e-9 3.125e-9 0.75e-9 1.25e-9 1.5e-9 1e-9",
        include_str!("../fixtures/native-logic/explicit-interface-clock-3.csv"),
    )
}

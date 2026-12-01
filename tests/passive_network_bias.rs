//! Independent `LTspice` 24.0.12 synthetic startup witnesses. The native
//! deck explicitly selects bias topology, aggregate equations and history.

use std::{f64::consts::TAU, path::Path};

use ngspice_rs::{
    analysis::{Plot, RunConfig},
    netlist::{Parser, source::parse_deck_text},
    primitives::{Complex, SpiceResult},
};

fn simulate(body: &str) -> SpiceResult<Vec<Plot>> {
    let source = format!(
        "Independent terminal startup\n.options reltol=1e-8 abstol=1e-12 vntol=1e-10\n{body}\n.end\n"
    );
    let netlist =
        Parser::new().parse_deck(&parse_deck_text(Path::new("network-bias.cir"), &source))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    circuit.finalize()?;
    config
        .plans_for(&netlist.analyses)?
        .iter()
        .map(|plan| plan.run(&mut circuit, &config.context()))
        .collect()
}

fn close(got: Complex, want: Complex, tol: f64) {
    let error = (got - want).magnitude();
    assert!(error <= tol, "{got:?} != {want:?}; error {error:e}");
}

fn at(plot: &Plot, name: &str, index: usize) -> Complex {
    plot.value(name, index).unwrap()
}

#[test]
fn capacitor_terminal_bias_is_aggregate_and_replaces_parasitic_network() -> SpiceResult<()> {
    let plots = simulate(
        "v1 s 0 2 ac 1\n\
         r1 s a 10\nc1 a 0 2u ic=.75 pn_terminal_bias_op=1000 pn_exact_ic=1 pn_report_dc=1\n\
         r2 s b 10\nc2 b 0 2u m=3 ic=.75 pn_terminal_bias_op=1000 pn_exact_ic=1\n\
         r3 s c 10\nc3 c 0 2u ic=.75 pn_rseries=5 pn_terminal_bias_op=.2 pn_exact_ic=1\n\
         r4 s d 10\nc4 d 0 2u m=3 ic=.75 pn_rseries=5 pn_rparallel=20 pn_cparallel=1u pn_lseries=3m pn_rseries_shunt=20 pn_terminal_bias_op=.2 pn_exact_ic=1\n\
         r5 s e 10\nc5 e 0 2u ic=0 pn_rseries=5 pn_rparallel=20 pn_terminal_bias_op=.2 pn_exact_ic=1\n\
         .op\n.dc v1 2 2.1 .1\n.ac lin 1 10000 10000\n.op",
    )?;
    for (node, want) in [
        ("v(a)", 0.750_124_987_501_249_9),
        ("v(b)", 0.750_124_987_501_249_9),
        ("v(c)", 1.166_666_666_666_667),
        ("v(d)", 1.166_666_666_666_667),
        ("v(e)", 0.666_666_666_666_666_6),
    ] {
        close(at(&plots[0], node, 0), Complex::real(want), 1e-9);
        close(at(&plots[3], node, 0), Complex::real(want), 1e-9);
    }
    close(
        at(&plots[0], "i(c1)", 0),
        Complex::real((2. - 0.750_124_987_501_249_9) / 10.),
        1e-9,
    );
    for (node, want) in [
        ("v(a)", 2.),
        ("v(b)", 2.),
        ("v(c)", 2.),
        ("v(d)", 0.8),
        ("v(e)", 4. / 3.),
    ] {
        close(at(&plots[1], node, 0), Complex::real(want), 1e-9);
    }
    let omega = TAU * 10000.;
    for (node, c, r) in [("v(a)", 2e-6, 0.), ("v(b)", 6e-6, 0.), ("v(c)", 2e-6, 5.)] {
        let y = Complex::real(1.) / Complex::new(r, -1. / (omega * c));
        close(
            at(&plots[2], node, 0),
            Complex::real(1.) / (Complex::real(1.) + Complex::real(10.) * y),
            1e-9,
        );
    }
    Ok(())
}

#[test]
fn inductor_terminal_bias_keeps_winding_current_and_replaces_shunts() -> SpiceResult<()> {
    let plots = simulate(
        "v1 s 0 2 ac 1\n\
         r1 s a 10\nl1 a 0 3m ic=.1 pn_terminal_bias_op={1e-5+1e-12/3m} pn_exact_ic=1 pn_control=0 pn_report_dc=1\n\
         r2 s b 10\nl2 b 0 3m m=3 ic=.1 pn_terminal_bias_op={1e-5+3e-12/3m} pn_exact_ic=1\n\
         r3 s c 10\nl3 c 0 3m ic=.1 pn_rseries=5 pn_rparallel=20 pn_terminal_bias_op=.05 pn_exact_ic=1\n\
         r4 s d 10\nl4 d 0 3m m=3 ic=.1 pn_rseries=5 pn_rparallel=20 pn_cparallel=1u pn_terminal_bias_op=.15 pn_exact_ic=1\n\
         r5 s e 10\nl5 e 0 3m ic=0 pn_rseries=5 pn_rparallel=20 pn_terminal_bias_op=.05 pn_exact_ic=1\n\
         .op\n.dc v1 2 2.1 .1\n.ac lin 1 10000 10000",
    )?;
    for (node, want) in [
        ("v(a)", 0.999_900_006_666_333_4),
        ("v(b)", 0.999_900_000_000_999_9),
        ("v(c)", 0.666_666_666_666_666_6),
        ("v(d)", 0.4),
        ("v(e)", 1.333_333_333_333_333),
    ] {
        close(at(&plots[0], node, 0), Complex::real(want), 1e-9);
    }
    close(
        at(&plots[0], "i(l1)", 0),
        Complex::real((2. - 0.999_900_006_666_333_4) / 10.),
        1e-9,
    );
    close(
        at(&plots[0], "i(l1#intrinsic)", 0),
        Complex::real(0.1),
        1e-9,
    );
    close(at(&plots[1], "v(a)", 0), Complex::real(0.), 1e-9);
    close(at(&plots[1], "v(c)", 0), Complex::real(4. / 7.), 1e-9);
    close(
        at(&plots[2], "v(a)", 0),
        Complex::new(0., TAU * 1e4 * 3e-3) / Complex::new(10., TAU * 1e4 * 3e-3),
        1e-9,
    );
    Ok(())
}

#[test]
fn exact_history_is_distinct_from_soft_bias_and_native_ic() -> SpiceResult<()> {
    let plots = simulate(
        "v1 s 0 2\n\
         r1 s a 10\nc1 a 0 2u ic=.75 pn_terminal_bias_tran=1000 pn_exact_ic=1\n\
         r2 s b 10\nc2 b 0 2u m=3 ic=.75 pn_terminal_bias_tran=1000 pn_exact_ic=1\n\
         r3 s c 10\nl1 c 0 3m ic=.1 pn_terminal_bias_tran={1e-5+1e-12/3m} pn_exact_ic=1\n\
         r4 s d 10\nl2 d 0 3m m=3 ic=.1 pn_terminal_bias_tran={1e-5+3e-12/3m} pn_exact_ic=1\n\
         r5 s e 10\nc3 e 0 2u ic=.75\n\
         .tran 1n 100n 0 1n\n.tran 1n 100n 0 1n uic",
    )?;
    let tran = &plots[0];
    for (node, want) in [
        ("v(a)", 0.750_124_987_501_249_9),
        ("v(b)", 0.750_124_987_501_249_9),
        ("v(c)", 0.999_900_006_666_333_4),
        ("v(d)", 0.999_900_000_000_999_9),
        ("v(e)", 2.),
    ] {
        close(at(tran, node, 0), Complex::real(want), 1e-9);
    }
    for (plot, start) in [(&plots[0], 1), (&plots[1], 0)] {
        assert!(plot.point_count() > start);
        for index in start..plot.point_count() {
            let time = at(plot, "time", index).re;
            for (node, copies) in [("v(a)", 1.), ("v(b)", 3.)] {
                let v = 1.25_f64.mul_add(-(-time / (10. * 2e-6 * copies)).exp_m1(), 0.75);
                close(at(plot, node, index), Complex::real(v), 2e-7);
            }
            for (node, copies) in [("v(c)", 1.), ("v(d)", 3.)] {
                let v = (-time / (3e-3 / (10. * copies))).exp();
                close(at(plot, node, index), Complex::real(v), 2e-7);
            }
        }
    }
    Ok(())
}

#[test]
fn hierarchy_preserves_fractional_multiplicity_and_zero_target() -> SpiceResult<()> {
    let plots = simulate(
        "v1 s 0 2\n\
         r1 s a 10\nx1 a 0 cell copies=.5 init=0\n\
         r2 s b 10\nx2 b 0 cell copies=3 init=.75\n\
         .subckt cell p n params: copies=1 init=1\n\
         c1 p n 2u m={copies} ic={init} pn_rseries=5 pn_rparallel=20 pn_terminal_bias_op=.2 pn_exact_ic=1\n\
         .ends\n.op",
    )?;
    close(at(&plots[0], "v(a)", 0), Complex::real(2. / 3.), 1e-9);
    close(at(&plots[0], "v(b)", 0), Complex::real(7. / 6.), 1e-9);
    Ok(())
}

#[test]
fn parallel_capacitance_has_independent_exact_startup_voltage() -> SpiceResult<()> {
    let plots = simulate(
        "v1 s 0 2\n\
         r1 s a 10\nc1 a 0 2u ic=.75 pn_rseries=5 pn_cparallel=1u pn_parallel_ic=.75 pn_terminal_bias_tran=.2 pn_exact_ic=1\n\
         r2 s b 10\nc2 b 0 2u m=3 ic=.75 pn_rseries=5 pn_cparallel=1u pn_parallel_ic=.75 pn_terminal_bias_tran=.2 pn_exact_ic=1\n\
         r3 s c 10\nl1 c 0 3m ic=.1 pn_rseries=5 pn_rparallel=20 pn_cparallel=1u pn_terminal_bias_tran=.05 pn_exact_ic=1\n\
         .tran 1n 10n 0 1n\n.tran 1n 10n 0 1n uic",
    )?;
    for node in ["v(a)", "v(b)"] {
        close(at(&plots[0], node, 0), Complex::real(7. / 6.), 1e-9);
        for (plot, index) in [(&plots[0], 1), (&plots[1], 0)] {
            let time = at(plot, "time", index).re;
            let copies = if node == "v(a)" { 1. } else { 3. };
            let slope = 0.125_f64 / (copies * 1e-6);
            close(
                at(plot, node, index),
                Complex::real(slope.mul_add(time, 0.75)),
                1e-7,
            );
        }
    }
    close(at(&plots[0], "v(c)", 0), Complex::real(2. / 3.), 1e-9);
    close(at(&plots[0], "v(c)", 1), Complex::real(2. / 3.), 1e-7);
    let time = at(&plots[1], "time", 0).re;
    close(at(&plots[1], "v(c)", 0), Complex::real(1e5 * time), 1e-7);
    Ok(())
}

#[test]
fn derivative_startup_keeps_the_reported_bias_distinct_from_exact_storage() -> SpiceResult<()> {
    let plots = simulate(
        "v1 s 0 2\n\
         r1 s a 10\nc1 a 0 2u ic=.75 pn_terminal_bias_tran=1000 pn_exact_ic=1 pn_report_dc=1\n\
         v2 x 0 PWL(0 0 1u 1)\nb1 y 0 v=1u*ddt(v(x))\nr2 y 0 1k\n\
         .tran 1n 10n 0 1n",
    )?;
    let plot = &plots[0];
    close(
        at(plot, "v(a)", 0),
        Complex::real(0.750_124_987_501_249_9),
        1e-9,
    );
    close(
        at(plot, "i(c1)", 0),
        Complex::real((2. - 0.750_124_987_501_249_9) / 10.),
        1e-9,
    );
    for index in 1..plot.point_count() {
        let t = at(plot, "time", index).re;
        let v = 1.25_f64.mul_add(-(-t / 20e-6).exp_m1(), 0.75);
        close(at(plot, "v(a)", index), Complex::real(v), 1e-7);
        close(at(plot, "v(y)", index), Complex::real(1.), 1e-8);
    }
    Ok(())
}

#[test]
fn coupled_inductors_use_exact_initial_currents_for_both_fluxes() -> SpiceResult<()> {
    let plots = simulate(
        "v1 s 0 2\nr1 s a 10\nr2 s b 10\n\
         l1 a 0 3m ic=.1 pn_terminal_bias_tran=0 pn_exact_ic=1\n\
         l2 b 0 3m ic=.05 pn_terminal_bias_tran=0 pn_exact_ic=1\n\
         k1 l1 l2 .5\n.tran 1n 100n 0 1n",
    )?;
    let plot = &plots[0];
    for index in 0..plot.point_count() {
        let t = at(plot, "time", index).re;
        // Exact solution of L di/dt = 2 - 10i using common and differential modes.
        let common = 0.125_f64 * (-t / 450e-6).exp();
        let differential = 0.025 * (-t / 150e-6).exp();
        close(
            at(plot, "v(a)", index),
            Complex::real(10. * (common - differential)),
            2e-7,
        );
        close(
            at(plot, "v(b)", index),
            Complex::real(10. * (common + differential)),
            2e-7,
        );
    }
    Ok(())
}

#[test]
fn aggregate_storage_local_bias_excludes_leakage_but_preserves_series_and_observation()
-> SpiceResult<()> {
    for copies in [0.5, 1., 2.] {
        for series in [0., 17.] {
            for initial in [-0.1, 0., 0.1] {
                let rs = series / copies;
                let leak = copies / 113.;
                let initial_report = if series == 0. {
                    "pn_report_init=2 pn_report_init_rstorage_factor=1"
                } else {
                    ""
                };
                let plots = simulate(&format!(
                    "v1 s 0 1 ac 1\nr1 s p 2\nc1 p 0 1u m={copies} ic={initial} pn_rseries={series} pn_rstorage_shunt=113 \
                    pn_storage_bias_aggregate=1 pn_storage_bias_exclude_shunt=1 \
                    pn_bias_op=1000 pn_bias_dc=1000 pn_bias_ac=1000 pn_bias_tran=1000 pn_bias_noise=1000 \
                    pn_report_dc=2 pn_report_dc_rstorage_factor=1 {initial_report}\n\
                    .op\n.dc v1 0 1 .5\n.ac lin 3 100 300\n.tran 1n 100n 0 1n"
                ))?;
                let bias = |source: f64| {
                    let current = (source - initial) / (2. + rs + 1e-3);
                    (
                        2.0f64.mul_add(-current, source),
                        current.mul_add(1e-3, initial),
                        current,
                    )
                };
                let check = |plot: &Plot, index, source| {
                    let (port, storage, current) = bias(source);
                    close(at(plot, "v(p)", index), Complex::real(port), 1e-10);
                    close(at(plot, "i(v1)", index), Complex::real(-current), 1e-10);
                    close(
                        at(plot, "i(c1)", index),
                        Complex::real(storage * leak),
                        1e-10,
                    );
                };
                check(&plots[0], 0, 1.);
                for (i, source) in [0., 0.5, 1.].into_iter().enumerate() {
                    check(&plots[1], i, source);
                }
                for (i, f) in [100., 200., 300.].into_iter().enumerate() {
                    let y = Complex::new(leak, TAU * f * copies * 1e-6);
                    let impedance = Complex::real(rs) + Complex::real(1.) / y;
                    let transfer = impedance / (Complex::real(2.) + impedance);
                    close(at(&plots[2], "v(p)", i), transfer, 1e-10);
                    close(
                        at(&plots[2], "i(c1)", i),
                        (Complex::real(1.) - transfer) / Complex::real(2.),
                        1e-10,
                    );
                }
                let tran = &plots[3];
                let (port, storage, current) = bias(1.);
                close(at(tran, "v(p)", 0), Complex::real(port), 1e-10);
                close(
                    at(tran, "i(c1)", 0),
                    Complex::real(if series == 0. {
                        storage * leak
                    } else {
                        current
                    }),
                    1e-10,
                );
                let total = 2. + rs;
                let asymptote = 1. / f64::mul_add(total, leak, 1.);
                let tau = copies * 1e-6 / (1. / total + leak);
                for i in 1..tran.point_count() {
                    let time = at(tran, "time", i).re;
                    let vc = f64::mul_add((storage - asymptote), (-time / tau).exp(), asymptote);
                    let current = (1. - vc) / total;
                    close(
                        at(tran, "v(p)", i),
                        Complex::real(2.0f64.mul_add(-current, 1.)),
                        2e-6,
                    );
                    close(at(tran, "i(c1)", i), Complex::real(current), 1e-6);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn aggregate_winding_bias_is_independent_of_parallel_copy_count() -> SpiceResult<()> {
    for copies in [0.5, 1., 2.] {
        for series in [0., 17.] {
            for initial in [-0.1, 0., 0.1] {
                let rs = series / copies;
                let gp = copies / 113.;
                let g = 1e-7;
                let factor = f64::mul_add(g, rs, 1.);
                let plots = simulate(&format!(
                    "v1 s 0 1 ac 1\nr1 s p 2\nl1 p 0 1m m={copies} ic={initial} pn_rseries={series} pn_rparallel=113 \
                    pn_storage_bias_aggregate=1 pn_bias_op={g} pn_bias_dc={g} pn_bias_ac={g} pn_bias_noise={g} pn_bias_tran={g} pn_report_dc=1 pn_control=0\n\
                    .op\n.dc v1 0 1 .5\n.ac lin 3 100 300\n.tran 1n 100n 0 1n"
                ))?;
                let bias = |source: f64| {
                    let voltage =
                        source.mul_add(0.5, -(initial / factor)) / (0.5 + gp + g / factor);
                    let current = f64::mul_add(g, voltage, initial) / factor;
                    (voltage, current)
                };
                let check = |plot: &Plot, index, source| {
                    let (voltage, current) = bias(source);
                    close(at(plot, "v(p)", index), Complex::real(voltage), 1e-10);
                    close(
                        at(plot, "i(l1#intrinsic)", index),
                        Complex::real(current),
                        1e-10,
                    );
                    close(
                        at(plot, "i(l1)", index),
                        Complex::real(f64::mul_add(gp, voltage, current)),
                        1e-10,
                    );
                };
                check(&plots[0], 0, 1.);
                for (i, source) in [0., 0.5, 1.].into_iter().enumerate() {
                    check(&plots[1], i, source);
                }
                for (i, f) in [100., 200., 300.].into_iter().enumerate() {
                    let y = Complex::real(gp)
                        + Complex::real(1.) / Complex::new(rs, TAU * f * 1e-3 / copies);
                    let transfer = Complex::real(1.) / (Complex::real(1.) + Complex::real(2.) * y);
                    close(at(&plots[2], "v(p)", i), transfer, 1e-10);
                }
                check(&plots[3], 0, 1.);
                let (_, i0) = bias(1.);
                let rth = 2. / 2.0f64.mul_add(gp, 1.);
                let vth = 1. / 2.0f64.mul_add(gp, 1.);
                let total = rth + rs;
                let tau = 1e-3 / copies / total;
                let steady = vth / total;
                for i in 1..plots[3].point_count() {
                    let time = at(&plots[3], "time", i).re;
                    let current = f64::mul_add((i0 - steady), (-time / tau).exp(), steady);
                    close(
                        at(&plots[3], "i(l1#intrinsic)", i),
                        Complex::real(current),
                        2e-7,
                    );
                    close(
                        at(&plots[3], "v(p)", i),
                        Complex::real(f64::mul_add(rth, -current, vth)),
                        4e-7,
                    );
                }
            }
        }
    }
    Ok(())
}

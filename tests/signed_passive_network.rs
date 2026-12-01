//! Signed constitutive coefficients are independent of thermal-generator laws.

use std::{f64::consts::TAU, path::Path};

use ngspice_rs::{
    analysis::{Plot, RunConfig},
    netlist::{Parser, source::parse_deck_text},
    primitives::{Complex, SpiceError, SpiceResult},
};

fn simulate(body: &str) -> SpiceResult<Vec<Plot>> {
    let source =
        format!("Signed storage\n.options reltol=1e-8 abstol=1e-12 vntol=1e-10\n{body}\n.end\n");
    let netlist =
        Parser::new().parse_deck(&parse_deck_text(Path::new("signed-network.cir"), &source))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    circuit.finalize()?;
    config
        .plans_for(&netlist.analyses)?
        .iter()
        .map(|plan| plan.run(&mut circuit, &config.context()))
        .collect()
}

fn first(body: &str) -> SpiceResult<Plot> {
    simulate(body)?
        .into_iter()
        .next()
        .ok_or_else(|| SpiceError::circuit("missing analysis"))
}

fn at(plot: &Plot, name: &str, index: usize) -> SpiceResult<Complex> {
    plot.value(name, index)
        .ok_or_else(|| SpiceError::circuit(format!("missing {name} at {index}")))
}

fn close(got: Complex, want: Complex, relative: f64, absolute: f64) {
    let error = (got - want).magnitude();
    assert!(
        error <= relative.mul_add(want.magnitude(), absolute),
        "{got:?} != {want:?}; error {error:e}"
    );
}

#[test]
fn signed_storage_and_loss_match_independent_ac_witnesses() -> SpiceResult<()> {
    // Independent LTspice 24.0.12, each 10 kHz, source AC 1 / DC 2,
    // a 10-ohm series drive and one storage network. For the damped
    // auxiliary winding cases Cpar=2p and Rpar=0 are explicitly written
    // in the reference circuit, rather than relying on implicit parasitics.
    for (card, re, im) in [
        (
            "c1 p 0 2u pn_rseries=-2",
            0.371_690_279_275_410_8,
            -0.624_991_236_537_541_6,
        ),
        (
            "c1 p 0 2u pn_rparallel=-20",
            0.273_352_996_995_218_1,
            -0.687_011_013_757_544_3,
        ),
        (
            "c1 p 0 2u pn_cparallel=-1u",
            0.716_956_800_324_897_7,
            -0.450_477_243_368_388_6,
        ),
        (
            "c1 p 0 2u pn_lseries=-3m pn_cparallel=2p",
            0.997_415_486_354_791_8,
            -0.050_772_373_732_434_57,
        ),
        (
            "c1 p 0 2u pn_lseries=3m pn_gseries_ac=-.05 pn_cparallel=2p",
            1.752_518_514_224_599,
            -0.450_969_160_816_498_3,
        ),
        (
            "c1 p 0 2u pn_lseries=-3m pn_gseries_ac=-.05 pn_cparallel=2p",
            1.497_007_811_313_457,
            -0.511_186_462_826_253_0,
        ),
        (
            "c1 p 0 2u pn_rseries=-2 pn_cparallel=-1u",
            0.877_949_136_818_117_7,
            -0.691_504_444_194_259_6,
        ),
        (
            "l1 p 0 3m pn_rseries=-2",
            0.997_752_466_545_723_4,
            0.052_956_259_414_895_1,
        ),
        (
            "l1 p 0 3m pn_rseries=1m pn_rparallel=-20",
            1.977_733_752_088_942,
            0.209_843_950_383_643_5,
        ),
        (
            "l1 p 0 3m pn_rseries=1m pn_cparallel=-1u",
            0.682_936_270_732_933_2,
            0.465_332_277_667_814_9,
        ),
        (
            "c1 p 0 -2u pn_rseries=0",
            0.387_726_636_739_151_4,
            0.487_231_661_432_318_6,
        ),
        (
            "l1 p 0 -3m pn_rseries=0",
            0.997_193_421_727_506_0,
            -0.052_902_754_095_551_2,
        ),
        (
            "c1 p 0 2u m=-2 pn_rseries=0",
            0.136_676_498_497_609_1,
            0.343_505_506_878_772_1,
        ),
        (
            "l1 p 0 3m m=-2 pn_rseries=0",
            0.988_867_420_279_108_5,
            -0.104_922_091_999_967_2,
        ),
    ] {
        let plot = first(&format!(
            "v1 s 0 2 ac 1\nr1 s p 10\n{card}\n.ac lin 1 10k 10k"
        ))?;
        close(at(&plot, "v(p)", 0)?, Complex::new(re, im), 2e-8, 1e-10);
    }
    Ok(())
}

#[test]
fn signed_bias_and_damping_are_physical_equations() -> SpiceResult<()> {
    for (card, expected) in [
        (
            "c1 p 0 2u ic=.75 pn_rseries=-2 pn_terminal_bias_op=1000 pn_exact_ic=1",
            0.750_124_987_501_249_9,
        ),
        (
            "c1 p 0 2u ic=.1 pn_rparallel=-20 pn_terminal_bias_op=1000",
            0.100_189_981_001_899_8,
        ),
        (
            "l1 p 0 3m ic=.75 pn_rseries=-2 pn_terminal_bias_op={1e-12/3m}",
            -5.499_999_981_666_667,
        ),
        (
            "l1 p 0 3m ic=.1 pn_rparallel=-20 pn_terminal_bias_op=-.05",
            2.,
        ),
        ("c1 p 0 2u pn_gterminal_dc=-.05", 4.),
        ("c1 p 0 2u m=-2 pn_gterminal_dc=.025", 4.),
    ] {
        let plot = first(&format!("v1 s 0 2\nr1 s p 10\n{card}\n.op"))?;
        close(at(&plot, "v(p)", 0)?, Complex::real(expected), 2e-8, 1e-10);
    }
    Ok(())
}

#[test]
fn signed_noise_selection_never_changes_electrical_coefficients() -> SpiceResult<()> {
    for (device, want) in [
        ("c1 p 0 2u", 2.128_643_511_035_140e-10),
        ("l1 p 0 3m", 5.725_653_305_296_391e-10),
    ] {
        let body =
            format!("v1 s 0 ac 1\nr1 s p 10 noisy=0\n{device} pn_rseries=0 pn_rparallel=-20");
        let plot = first(&format!(
            "{body} pn_rparallel_noise_abs=1\n.noise v(p) v1 lin 2 10k 20k"
        ))?;
        close(
            at(&plot, "onoise_spectrum", 0)?,
            Complex::real(want),
            3e-4,
            1e-22,
        );
        close(
            at(&plot, "inoise_spectrum", 0)?,
            Complex::real(2.878_896_273_035_901e-10),
            3e-4,
            1e-22,
        );
        let invalid = first(&format!("{body}\n.noise v(p) v1 lin 2 10k 20k"));
        assert!(invalid.is_err_and(|e| e.to_string().contains("undefined thermal noise")));
        let quiet = first(&format!(
            "{body} pn_noiseless=1\n.noise v(p) v1 lin 2 10k 20k"
        ))?;
        close(at(&quiet, "onoise_spectrum", 0)?, Complex::real(0.), 0., 0.);
        let with_policy = first(&format!(
            "{body} pn_rparallel_noise_abs=1\n.ac lin 1 10k 10k"
        ))?;
        let without_policy = first(&format!("{body} pn_noiseless=1\n.ac lin 1 10k 10k"))?;
        assert_eq!(
            at(&with_policy, "v(p)", 0)?,
            at(&without_policy, "v(p)", 0)?
        );
    }
    for card in [
        "c1 p 0 2u pn_rseries=-2",
        "c1 p 0 2u pn_lseries=3m pn_gseries_ac=-.05 pn_gseries_noise=1",
        "c1 p 0 2u pn_lseries=3m pn_rseries_shunt=-20",
        "c1 p 0 2u pn_rstorage_shunt=-20",
    ] {
        let body = format!("v1 s 0 ac 1\nr1 s p 10 noisy=0\n{card}");
        assert!(
            first(&format!("{body}\n.noise v(p) v1 lin 2 10k 20k"))
                .is_err_and(|e| e.to_string().contains("undefined thermal noise"))
        );
        let plot = first(&format!(
            "{body} pn_noiseless=1\n.noise v(p) v1 lin 2 10k 20k"
        ))?;
        close(at(&plot, "onoise_spectrum", 0)?, Complex::real(0.), 0., 0.);
    }
    Ok(())
}

#[test]
fn signed_voltage_output_capacitances_match_explicit_impedance() -> SpiceResult<()> {
    let w = TAU * 1e4;
    for (key, expected) in [
        (
            "pn_cparallel",
            Complex::real(1.) / Complex::new(1.2, -2. * w * 1e-6),
        ),
        ("pn_cseries_shunt", {
            let z = Complex::real(1.) / Complex::new(0.5, -w * 1e-6);
            Complex::real(10.) / (Complex::real(10.) + z)
        }),
    ] {
        let plot = first(&format!(
            "v1 p 0 ac 1 pn_rseries=2 {key}=-1u\nr1 p 0 10\n.ac lin 1 10k 10k"
        ))?;
        close(at(&plot, "v(p)", 0)?, expected, 1e-10, 1e-12);
    }
    Ok(())
}

#[test]
fn signed_transient_storage_uses_exact_history_and_stable_signed_dynamics() -> SpiceResult<()> {
    // Negative storage and negative resistance cancel in the time constant.
    // The initial physical charge/flux retains its sign, not its magnitude.
    let cap = first(
        "v1 s 0 2\nr1 s p -10\nc1 p 0 -2u ic=.5 pn_rseries=0 pn_exact_ic=1\n.tran 100n 40u 0 100n",
    )?;
    let ind = first(
        "v1 s 0 2\nr1 s p -10\nl1 p 0 -3m ic=-.05 pn_rseries=0 pn_exact_ic=1\n.tran 1u 600u 0 1u",
    )?;
    for (plot, name, reference) in [
        (&cap, "v(p)", 1.796_997_918_135_468),
        (&ind, "i(l1)", -0.179_699_745_023_032_3),
    ] {
        close(
            at(plot, name, plot.point_count() - 1)?,
            Complex::real(reference),
            2e-5,
            1e-7,
        );
    }
    for (plot, name, final_value, initial, tau) in [
        (&cap, "v(p)", 2.0_f64, 0.5, 20e-6),
        (&ind, "i(l1)", -0.2, -0.05, 300e-6),
    ] {
        for index in 1..plot.point_count() {
            let time = at(plot, "time", index)?.re;
            let expected = (initial - final_value).mul_add((-time / tau).exp(), final_value);
            close(at(plot, name, index)?, Complex::real(expected), 2e-4, 1e-6);
        }
    }
    Ok(())
}

#[test]
fn invalid_scaling_and_indefinite_coupling_remain_diagnostic() -> SpiceResult<()> {
    for card in [
        "c1 p 0 1e300 m=-1e300 pn_rseries=0",
        "c1 p 0 1e-300 m=-1e-300 pn_rseries=0",
        "l1 p 0 1e300 m=-1e-300 pn_rseries=0",
        "c1 p 0 1u m=-1e300 pn_rparallel=1e-300",
        "c1 p 0 1u pn_gterminal_dc=1e300 m=-1e300",
        "c1 p 0 1u pn_noiseless=2",
        "c1 p 0 1u pn_rparallel_noise_abs=-1",
        "c1 p 0 1u pn_rparallel=-10",
        "l1 p 0 -3m pn_rseries=1\nl2 p 0 1m\nk1 l1 l2 .1",
        "l1 p 0 -3m pn_rseries=1\nl2 p 0 -1m pn_rseries=1\nk1 l1 l2 .1",
    ] {
        assert!(
            first(&format!("v1 s 0 2\nr1 s p 10\n{card}\n.op")).is_err(),
            "{card}"
        );
    }
    Ok(())
}

/// Transfer of one independently selected Johnson generator through the
/// signed electrical circuit. The expected density uses the exact lumped
/// network transfer, rather than a second simulation of the same stamp.
fn check_thermal_site(
    body: &str,
    flag: &str,
    gain: Complex,
    transfer: Complex,
    conductance_magnitude: f64,
    temperature: f64,
) -> SpiceResult<()> {
    use ngspice_rs::devices::noise::{BOLTZMANN, CELSIUS_TO_KELVIN};

    let analysis = ".noise v(p) v1 lin 2 10k 20k";
    let want = (4. * BOLTZMANN * (temperature + CELSIUS_TO_KELVIN) * conductance_magnitude).sqrt()
        * transfer.magnitude();
    let plot = first(&format!("{body} {flag}=1\n{analysis}"))?;
    close(
        at(&plot, "onoise_spectrum", 0)?,
        Complex::real(want),
        2e-10,
        1e-22,
    );
    close(
        at(&plot, "inoise_spectrum", 0)?,
        Complex::real(want / gain.magnitude()),
        2e-10,
        1e-22,
    );
    let invalid = first(&format!("{body}\n{analysis}"));
    assert!(
        invalid.is_err_and(|e| e.to_string().contains("undefined thermal noise")),
        "{body}"
    );
    // Selecting a different loss site must not silently enable this one.
    let other = if flag == "pn_rparallel_noise_abs" {
        "pn_rseries_noise_abs"
    } else {
        "pn_rparallel_noise_abs"
    };
    assert!(
        first(&format!("{body} {other}=1\n{analysis}"))
            .is_err_and(|e| e.to_string().contains("undefined thermal noise")),
        "{body}"
    );
    let quiet = first(&format!("{body} {flag}=1 pn_noiseless=1\n{analysis}"))?;
    close(at(&quiet, "onoise_spectrum", 0)?, Complex::real(0.), 0., 0.);
    let ac = first(&format!("{body} {flag}=1\n.ac lin 1 10k 10k"))?;
    close(at(&ac, "v(p)", 0)?, gain, 1e-10, 1e-12);
    Ok(())
}

#[test]
fn signed_series_and_shunt_thermal_sites_have_independent_magnitude_policies() -> SpiceResult<()> {
    let w = TAU * 1e4;
    let one = Complex::real(1.);
    let drive = Complex::real(10.);
    for copies in [0.5, 2.] {
        for temperature in [-40., 77.] {
            for (device, storage) in [
                ("c1 p 0 2u", Complex::new(0., -1. / (w * 2e-6 * copies))),
                ("l1 p 0 3m", Complex::new(0., w * 3e-3 / copies)),
                ("c1 p 0 -2u", Complex::new(0., 1. / (w * 2e-6 * copies))),
                ("l1 p 0 -3m", Complex::new(0., -w * 3e-3 / copies)),
            ] {
                let body = format!(
                    "v1 s 0 ac 1\nr1 s p 10 noisy=0\n{device} m={copies} temp={temperature}"
                );
                let r = -2. / copies;
                let impedance = Complex::real(r) + storage;
                let gain = impedance / (drive + impedance);
                check_thermal_site(
                    &format!("{body} pn_rseries=-2"),
                    "pn_rseries_noise_abs",
                    gain,
                    drive * Complex::real(r) / (drive + impedance),
                    (1. / r).abs(),
                    temperature,
                )?;

                let g = -copies / 37.;
                let shunted = one / (one / storage + Complex::real(g));
                let gain = shunted / (drive + shunted);
                let transfer = one / (one / drive + one / shunted);
                for (field, flag) in [
                    ("pn_rstorage_shunt=-37", "pn_rstorage_shunt_noise_abs"),
                    ("pn_rparallel=-37", "pn_rparallel_noise_abs"),
                    (
                        "pn_gstorage_ac={-1/37} pn_gstorage_noise=1",
                        "pn_gstorage_noise_abs",
                    ),
                    (
                        "pn_gterminal_ac={-1/37} pn_gterminal_noise=1",
                        "pn_gterminal_noise_abs",
                    ),
                ] {
                    check_thermal_site(
                        &format!("{body} {field}"),
                        flag,
                        gain,
                        transfer,
                        g.abs(),
                        temperature,
                    )?;
                }

                let auxiliary =
                    one / (one / Complex::new(0., w * 4e-3 / copies) + Complex::real(g));
                let impedance = auxiliary + storage;
                let gain = impedance / (drive + impedance);
                for (field, flag) in [
                    ("pn_rseries_shunt=-37", "pn_rseries_shunt_noise_abs"),
                    (
                        "pn_gseries_ac={-1/37} pn_gseries_noise=1",
                        "pn_gseries_noise_abs",
                    ),
                ] {
                    check_thermal_site(
                        &format!("{body} pn_lseries=4m {field}"),
                        flag,
                        gain,
                        auxiliary * drive / (drive + impedance),
                        g.abs(),
                        temperature,
                    )?;
                }
            }
        }
    }
    Ok(())
}

#[test]
fn derived_damping_is_noiseless_by_default_and_explicitly_selectable() -> SpiceResult<()> {
    let base = "v1 s 0 ac 1\nr1 s p 10 noisy=0\nc1 p 0 2u m=2 temp=77 \
                pn_gterminal_positive_storage_ac=-1e4";
    let plot = first(&format!("{base}\n.noise v(p) v1 lin 2 10k 20k"))?;
    close(at(&plot, "onoise_spectrum", 0)?, Complex::real(0.), 0., 0.);
    let admittance = Complex::new(-0.04, TAU * 1e4 * 4e-6);
    let transfer = Complex::real(1.) / (Complex::real(0.1) + admittance);
    check_thermal_site(
        &format!("{base} pn_gterminal_derived_noise=1"),
        "pn_gterminal_derived_noise_abs",
        Complex::real(0.1) * transfer,
        transfer,
        0.04,
        77.,
    )?;
    Ok(())
}

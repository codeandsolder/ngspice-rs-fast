//! Circuit-coupled VDMOS noise spectral references from native ngspice 47.
//! Four physical generators are resolved from the prepared model; the solver
//! owns adjoint transfer, frequencies, ordering and integrated observations.
use super::{ReferencePlot, run_one, run_plots};
use ngspice_rs::primitives::SpiceResult;

fn run_reference(source: &str) -> SpiceResult<Vec<ReferencePlot>> {
    run_plots(source, "noise v(drain) vdd dec 4 1k 1Meg 1")
}

fn near(name: &str, actual: f64, reference: f64) {
    assert!(
        (actual - reference).abs() <= 0.006 * reference.abs(),
        "{name}: Rust {actual:e}, ngspice47 {reference:e}"
    );
}

#[test]
fn n_p_vdmos_noise_matches_c47_individual_generators_and_total() {
    // ngspice47 `vdmosnoi.c`: thermal RD, RS, channel, and 1/f.
    // The producer names C's id and 1overf generators channel and flicker.
    // A drain resistor adds its independent thermal generator. Both N and P
    // versions use mirrored biases and `vto` and have the same spectrum.
    let expected_at_1k = [
        ("onoise_spectrum", 5.929_591e-11),
        ("inoise_spectrum", 2.288_872e-9),
        ("onoise_m1_rd", 4.344_423e-11),
        ("onoise_m1_rs", 3.830_353e-11),
        ("onoise_m1_channel", 7.060_840e-12),
        ("onoise_m1_flicker", 5.838_111e-13),
        ("onoise_m1", 5.835_031e-11),
    ];
    let expected_at_1meg = [
        ("onoise_spectrum", 5.929_086e-11),
        ("inoise_spectrum", 2.288_769e-9),
        ("onoise_m1_rd", 4.344_421e-11),
        ("onoise_m1_rs", 3.830_037e-11),
        ("onoise_m1_channel", 7.060_471e-12),
        ("onoise_m1_flicker", 1.846_076e-14),
        ("onoise_m1", 5.834_525e-11),
    ];
    for (kind, source) in [
        ("N", include_str!("../fixtures/vdmos/n_noise.cir")),
        ("P", include_str!("../fixtures/vdmos/p_noise.cir")),
    ] {
        let plots = run_reference(source).unwrap_or_else(|error| panic!("{kind} noise: {error}"));
        assert_eq!(plots.len(), 2, "{kind}: both noise plots required");
        let spectrum = &plots[0];
        assert_eq!(spectrum.point_count(), 13);
        for (index, reference) in [(0_usize, &expected_at_1k), (12, &expected_at_1meg)] {
            for &(column, expected) in reference {
                let observed = spectrum
                    .value(column, index)
                    .unwrap_or_else(|| panic!("{kind}: missing {column}"))
                    .re;
                near(&format!("{kind} {column} at {index}"), observed, expected);
            }
        }
    }
}

/// Independent ngspice 47 device noise at both ends of its 13-point sweep.
/// The four contributions must remain separate, preserving C model/instance
/// multiplicity and the bias-dependent temperature of the thermal variant.
#[test]
fn electrothermal_and_multiplicity_noise_matches_ngspice47() {
    let multiplier_at_1k = [
        ("onoise_spectrum", 2.894_535e-11),
        ("inoise_spectrum", 4.599_442e-9),
        ("onoise_m1_rd", 2.215_948e-11),
        ("onoise_m1_rs", 1.838_298e-11),
        ("onoise_m1_channel", 1.508_072e-12),
        ("onoise_m1_flicker", 1.315_865e-13),
        ("onoise_m1", 2.883_172e-11),
    ];
    let multiplier_at_1meg = [
        ("onoise_spectrum", 2.894_437e-11),
        ("inoise_spectrum", 4.599_407e-9),
        ("onoise_m1_rd", 2.215_946e-11),
        ("onoise_m1_rs", 1.838_196e-11),
        ("onoise_m1_channel", 1.508_021e-12),
        ("onoise_m1_flicker", 4.160_990e-15),
        ("onoise_m1", 2.883_075e-11),
    ];
    let electrothermal_at_1k = [
        ("onoise_spectrum", 5.987_219e-11),
        ("inoise_spectrum", 2.298_501e-9),
        ("onoise_m1_rd", 4.382_065e-11),
        ("onoise_m1_rs", 3.871_099e-11),
        ("onoise_m1_channel", 7.284_347e-12),
        ("onoise_m1_flicker", 5.967_101e-13),
        ("onoise_m1", 5.892_544e-11),
    ];
    let electrothermal_at_1meg = [
        ("onoise_spectrum", 5.987_941e-11),
        ("inoise_spectrum", 2.295_411e-9),
        ("onoise_m1_rd", 4.381_886e-11),
        ("onoise_m1_rs", 3.871_579e-11),
        ("onoise_m1_channel", 7.330_526e-12),
        ("onoise_m1_flicker", 1.898_925e-14),
        ("onoise_m1", 5.892_997e-11),
    ];
    for (name, source, expected_first, expected_last) in [
        (
            "NMOS m=4",
            include_str!("../fixtures/vdmos/n_multiplier.cir"),
            &multiplier_at_1k,
            &multiplier_at_1meg,
        ),
        (
            "PMOS m=4",
            include_str!("../fixtures/vdmos/p_multiplier.cir"),
            &multiplier_at_1k,
            &multiplier_at_1meg,
        ),
        (
            "NMOS junction+case",
            include_str!("../fixtures/vdmos/n_thermal.cir"),
            &electrothermal_at_1k,
            &electrothermal_at_1meg,
        ),
        (
            "PMOS junction+case",
            include_str!("../fixtures/vdmos/p_thermal.cir"),
            &electrothermal_at_1k,
            &electrothermal_at_1meg,
        ),
    ] {
        let plots = run_reference(source).unwrap_or_else(|error| panic!("{name} noise: {error}"));
        assert_eq!(plots.len(), 2, "{name} must provide both noise plots");
        let spectrum = &plots[0];
        assert_eq!(spectrum.point_count(), 13, "{name}");
        // ngspice47 `vdmosacld.c` has a known electrothermal AC sign
        // inconsistency with its own DC power Jacobian. At 1 kHz this
        // changes the individual *adjoint* noise transfers by up to ~1.3%
        // for the self-heating test. At 1 MHz thermal feedback decouples and
        // all seven C47 outputs agree to ~1e-7 relative. Validate that C
        // reference at high frequency, not C's incorrect thermal AC sign.
        // The finite-difference DC/AC consistency is tested separately in
        // `reference::electrothermal_small_signal_is_derivative_of_its_dc_residual`.
        let samples = if name.contains("junction+case") {
            &[(12, expected_last)][..]
        } else {
            &[(0, expected_first), (12, expected_last)][..]
        };
        for &(index, expected) in samples {
            for &(variable, reference) in expected {
                let observed = spectrum
                    .value(variable, index)
                    .unwrap_or_else(|| panic!("{name}: missing {variable} at {index}"))
                    .re;
                near(
                    &format!("{name} {variable} at {index}"),
                    observed,
                    reference,
                );
            }
        }
    }
}

#[test]
fn prepared_vdmos_noise_is_separate_for_instances_sharing_one_model() {
    // Two devices share a model but have different instance multipliers, so
    // neither the physical bias nor any generated noise source may be cached
    // solely by model ID. These are C47 source-by-source references.
    let spectrum =
        &run_reference(include_str!("../fixtures/vdmos/n_two_instances.cir")).unwrap()[0];
    assert_eq!(spectrum.point_count(), 13);
    for (index, reference) in [
        (
            0,
            [
                ("onoise_spectrum", 2.894_532e-11),
                ("inoise_spectrum", 4.599_437e-9),
                ("onoise_m1_rd", 1.107_974e-11),
                ("onoise_m1_rs", 9.191_491e-12),
                ("onoise_m1_channel", 7.540_361e-13),
                ("onoise_m1_flicker", 5.727_637e-14),
                ("onoise_m1", 1.441_583e-11),
                ("onoise_m2_rd", 1.919_067e-11),
                ("onoise_m2_rs", 1.592_013e-11),
                ("onoise_m2_channel", 1.306_029e-12),
                ("onoise_m2_flicker", 1.107_257e-13),
                ("onoise_m2", 2.496_899e-11),
            ],
        ),
        (
            12,
            [
                ("onoise_spectrum", 2.894_437e-11),
                ("inoise_spectrum", 4.599_407e-9),
                ("onoise_m1_rd", 1.107_973e-11),
                ("onoise_m1_rs", 9.190_981e-12),
                ("onoise_m1_channel", 7.540_103e-13),
                ("onoise_m1_flicker", 1.811_176e-15),
                ("onoise_m1", 1.441_538e-11),
                ("onoise_m2_rd", 1.919_065e-11),
                ("onoise_m2_rs", 1.591_925e-11),
                ("onoise_m2_channel", 1.305_984e-12),
                ("onoise_m2_flicker", 3.501_333e-15),
                ("onoise_m2", 2.496_816e-11),
            ],
        ),
    ] {
        for (variable, expected) in reference {
            near(
                &format!("two-instance {variable} at {index}"),
                spectrum.value(variable, index).unwrap().re,
                expected,
            );
        }
    }
}

#[test]
fn prepared_vdmos_noise_with_hot_ambient_thermal_and_multiplicity_matches_c47() {
    // At TEMP=75C the junction equilibrates at 75.35269C in C47. M=4
    // scales conductances and thermal network; this covers the combined
    // dimensions rather than only either independent parameter.
    let spectrum = &run_reference(include_str!(
        "../fixtures/vdmos/n_thermal_multiplier_hot.cir"
    ))
    .unwrap()[0];
    for (index, reference) in [
        (
            0,
            [
                ("onoise_spectrum", 3.126_840e-11),
                ("inoise_spectrum", 4.716_335e-9),
                ("onoise_m1_rd", 2.386_967e-11),
                ("onoise_m1_rs", 1.988_229e-11),
                ("onoise_m1_channel", 2.041_578e-12),
                ("onoise_m1_flicker", 1.651_474e-13),
                ("onoise_m1", 3.113_297e-11),
            ],
        ),
        (
            12,
            [
                ("onoise_spectrum", 3.126_726e-11),
                ("inoise_spectrum", 4.715_844e-9),
                ("onoise_m1_rd", 2.386_962e-11),
                ("onoise_m1_rs", 1.988_114e-11),
                ("onoise_m1_channel", 2.042_306e-12),
                ("onoise_m1_flicker", 5.224_281e-15),
                ("onoise_m1", 3.113_181e-11),
            ],
        ),
    ] {
        for (variable, expected) in reference {
            near(
                &format!("75C thermal m4 {variable} at {index}"),
                spectrum.value(variable, index).unwrap().re,
                expected,
            );
        }
    }
}

#[test]
fn high_power_electrothermal_noise_starts_from_c47_dc_equilibrium() {
    // Independent DC reference ensures the noise adjoint is linearizing the
    // same *heated* circuit as C47, not silently computing the correct noise
    // formulas around an incorrect initial thermal operating point.
    for (name, source, reference) in [
        (
            "NMOS",
            include_str!("../fixtures/vdmos/n_thermal.cir"),
            [32.31293, 31.25034, -1.169_720, 0.302_803_4],
        ),
        (
            "PMOS",
            include_str!("../fixtures/vdmos/p_thermal.cir"),
            [32.31293, 31.25034, 1.169_720, -0.302_803_4],
        ),
        (
            "NMOS m4, ambient 75C",
            include_str!("../fixtures/vdmos/n_thermal_multiplier_hot.cir"),
            [75.35269, 75.28215, -1.192_111, 0.078_894_89],
        ),
    ] {
        let plot = run_one(source, "op").unwrap();
        for (variable, c47) in ["v(junction)", "v(case)", "i(vdd)", "v(drain)"]
            .into_iter()
            .zip(reference)
        {
            let measured = plot.value(variable, 0).unwrap().re;
            assert!(
                (measured - c47).abs()
                    <= ngspice_conformance::arithmetic::product_add(0.0001, c47.abs(), 1e-6),
                "{name} {variable}: Rust {measured:e}, ngspice47 {c47:e}",
            );
        }
    }
}

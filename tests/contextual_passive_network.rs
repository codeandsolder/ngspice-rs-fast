//! Contextual storage uses one effective constitutive law for all analyses.

use ngspice_conformance::arithmetic as oracle_math;

use std::path::Path;

use ngspice_rs::{
    analysis::{Plot, RunConfig},
    devices::ModelContext,
    netlist::{Parser, ast::Netlist, source::parse_deck_text, writer::write_netlist},
    primitives::{Complex, SpiceError, SpiceResult},
};

fn parse(body: &str) -> SpiceResult<Netlist> {
    Parser::new().parse_deck(&parse_deck_text(
        Path::new("contextual-storage.cir"),
        &format!(
            "Contextual storage\n.options reltol=1e-8 abstol=1e-12 vntol=1e-10\n{body}\n.end\n"
        ),
    ))
}

fn at(plot: &Plot, name: &str, index: usize) -> SpiceResult<Complex> {
    plot.value(name, index)
        .ok_or_else(|| SpiceError::circuit(format!("missing {name}")))
}

fn close(got: Complex, expected: Complex, relative: f64, absolute: f64) {
    let error = (got - expected).magnitude();
    assert!(
        error <= relative.mul_add(expected.magnitude(), absolute),
        "{got:?} != {expected:?}; error {error:e}"
    );
}

fn simulate(body: &str) -> SpiceResult<Plot> {
    let netlist = parse(body)?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    circuit.finalize()?;
    config
        .plans_for(&netlist.analyses)?
        .first()
        .ok_or_else(|| SpiceError::circuit("missing analysis"))?
        .run(&mut circuit, &config.context())
}

#[test]
fn temperature_polynomials_match_independent_frequency_witnesses() -> SpiceResult<()> {
    for (card, ambient, nominal, expected) in [
        (
            "c1 p 0 2u pn_rseries=5 pn_storage_tc=.01",
            27.,
            27.,
            Complex::new(0.479_755_084_938_670_5, -0.275_998_499_501_446_1),
        ),
        (
            "c1 p 0 2u pn_rseries=5 pn_storage_tc=.01",
            127.,
            27.,
            Complex::new(0.377_157_720_150_580_1, -0.165_214_046_007_768),
        ),
        (
            "c1 p 0 2u pn_rseries=5 pn_storage_tc=.01 temp=27",
            127.,
            50.,
            Complex::new(0.547_929_671_403_275_4, -0.311_468_516_975_524_5),
        ),
        (
            "c1 p 0 2u pn_rseries=5 pn_storage_tc=.01 temp=127",
            27.,
            50.,
            Complex::new(0.388_287_261_951_289_9, -0.183_346_715_654_858_7),
        ),
        (
            "c1 p 0 2u pn_rseries=0 pn_storage_tc=(.01 .0001 .000001)",
            127.,
            27.,
            Complex::new(0.038_071_760_847_620_64, -0.191_369_542_700_980_1),
        ),
        (
            "l1 p 0 3m pn_rseries=5 pn_storage_tc=.01 pn_storage_tnom=27",
            27.,
            50.,
            Complex::new(0.995_804_850_111_916_2, 0.052_717_808_276_448_47),
        ),
        (
            "l1 p 0 3m pn_rseries=5 pn_storage_tc=.01 pn_storage_tnom=27",
            127.,
            50.,
            Complex::new(0.998_946_239_258_188_7, 0.026_483_896_040_925_36),
        ),
        (
            "l1 p 0 3m pn_rseries=1m pn_storage_tc=.01 pn_storage_tnom=50",
            127.,
            27.,
            Complex::new(0.999_102_355_049_804_3, 0.029_945_774_797_451_43),
        ),
        (
            "l1 p 0 3m pn_rseries=1m pn_storage_tc=.01 .0001 pn_storage_tnom=27",
            127.,
            50.,
            Complex::new(0.999_687_346_817_795_6, 0.017_678_353_090_716_01),
        ),
    ] {
        let plot = simulate(&format!(
            "v1 s 0 2 ac 1\nr1 s p 10\n{card}\n.options temp={ambient} tnom={nominal}\n.ac lin 1 10k 10k"
        ))?;
        close(at(&plot, "v(p)", 0)?, expected, 2e-8, 1e-10);
    }
    Ok(())
}

#[test]
fn contextual_leakage_and_storage_follow_signed_effective_value() -> SpiceResult<()> {
    for (base, m, tc, local, expected) in [
        (1e9, 1., 0.01, "", 1.960_784_313_725_49),
        (1e9, 1., 0.01, "temp=27", 1.980_198_019_801_98),
        (1e9, 1., -0.01, "", 2.),
        (-1e9, 1., -0.02, "", 1.980_198_019_801_98),
        (1e9, -2., -0.02, "", 1.960_784_313_725_49),
        (1e9, -2., 0.01, "", 2.),
    ] {
        let plot = simulate(&format!(
            "v1 s 0 2\nr1 s p 10\nc1 p 0 {base} m={m} pn_storage_tc={tc} {local} pn_gterminal_positive_storage_dc=1e-12 pn_gterminal_positive_storage_tran=1e-12\n.temp 127\n.op"
        ))?;
        close(at(&plot, "v(p)", 0)?, Complex::real(expected), 2e-9, 1e-12);
    }
    for tc in [0.01, -0.01, -0.02] {
        let plot = simulate(&format!(
            "v1 s 0 2\nr1 s p 10\nl1 p 0 1e-10 pn_rseries=5 pn_storage_tc={tc} pn_storage_tnom=27 pn_gterminal_dc=.01\n.temp 127\n.op"
        ))?;
        close(
            at(&plot, "v(p)", 0)?,
            Complex::real(0.645_161_290_322_580_5),
            2e-9,
            1e-12,
        );
    }
    Ok(())
}

#[test]
fn one_elaboration_rebinds_temperature_and_nominal_context_without_topology_changes()
-> SpiceResult<()> {
    let netlist = parse(
        ".param tc=-.01\nv1 s 0 2 ac 1\nr1 s p 10\nc1 p 0 2u pn_storage_tc={tc} pn_gterminal_positive_storage_dc=1e-12\n.ac lin 1 10k 10k",
    )?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    circuit.finalize()?;
    let initial_nodes = circuit.nodes().nodes().to_vec();
    let initial_devices = circuit.device_count();
    let plans = config.plans_for(&netlist.analyses)?;
    let plan = plans
        .first()
        .ok_or_else(|| SpiceError::circuit("missing AC plan"))?;
    for (temperature, nominal, effective) in [
        (27., 27., 2e-6),
        (127., 27., 0.),
        (227., 27., -2e-6),
        (127., 127., 2e-6),
        (27., 27., 2e-6),
    ] {
        let model = ModelContext::new(temperature, nominal);
        let primary = circuit
            .device("c1")
            .ok_or_else(|| SpiceError::circuit("missing primary"))?;
        let storage = primary
            .storage_element(&model)
            .ok_or_else(|| SpiceError::circuit("missing storage"))??;
        assert_eq!(storage.value, effective);
        assert_eq!(
            primary.observation_parameter("capacitance", &model)?,
            Some(effective)
        );
        let damping = circuit
            .device("rc1#storage_derived_damping")
            .ok_or_else(|| SpiceError::circuit("missing derived conductance"))?;
        assert_eq!(
            damping.observation_parameter("g", &model)?,
            Some(effective.max(0.) * 1e-12)
        );
        let mut context = config.context();
        context.temperature = temperature;
        context.nominal_temperature = nominal;
        let plot = plan.run(&mut circuit, &context)?;
        let expected =
            Complex::real(1.) / Complex::new(1., std::f64::consts::TAU * 1e5 * effective);
        close(at(&plot, "v(p)", 0)?, expected, 2e-9, 1e-12);
        assert_eq!(circuit.nodes().nodes(), initial_nodes);
        assert_eq!(circuit.device_count(), initial_devices);
    }
    Ok(())
}

#[test]
fn symbolic_vector_roundtrip_and_occurrence_parameters_are_preserved() -> SpiceResult<()> {
    let source = ".subckt cell p n params: k=.01\nc1 p n 2u pn_storage_tc=({k} 0 0 0 0 0 0 1e-16)\n.ends\nv1 s 0 ac 1\nr1 s a 10\nr2 s b 10\nx1 a 0 cell k=.01\nx2 b 0 cell k=-.01\n.temp 127\n.ac lin 1 10k 10k";
    let netlist = parse(source)?;
    let rendered = write_netlist(&netlist)?;
    assert!(rendered.contains("pn_storage_tc=("));
    let reparsed =
        Parser::new().parse_deck(&parse_deck_text(Path::new("roundtrip.cir"), &rendered))?;
    let config = RunConfig::from_netlist(&reparsed)?;
    let circuit = config.circuit(&reparsed)?;
    let model = ModelContext::new(127., 27.);
    for (name, effective) in [("c.x1.c1", 6e-6), ("c.x2.c1", 2e-6)] {
        let device = circuit
            .device(name)
            .ok_or_else(|| SpiceError::circuit(format!("missing {name}")))?;
        let storage = device
            .storage_element(&model)
            .ok_or_else(|| SpiceError::circuit("missing storage"))??;
        close(
            Complex::real(storage.value),
            Complex::real(effective),
            1e-12,
            1e-18,
        );
    }
    Ok(())
}

#[test]
fn only_main_storage_is_temperature_scaled_and_local_noise_temperature_is_used() -> SpiceResult<()>
{
    for (thermal, explicit, frequency) in [
        (
            "c1 p 0 2u pn_rseries=5 pn_lseries=3m pn_cparallel=1u pn_storage_tc=.01",
            "c1 p 0 4u pn_rseries=5 pn_lseries=3m pn_cparallel=1u",
            1e6,
        ),
        (
            "l1 p 0 3m pn_rseries=5 pn_rparallel=20 pn_cparallel=1u pn_storage_tc=.01 pn_storage_tnom=27",
            "l1 p 0 6m pn_rseries=5 pn_rparallel=20 pn_cparallel=1u",
            1e4,
        ),
    ] {
        let run = |card| {
            simulate(&format!(
                "v1 s 0 2 ac 1\nr1 s p 10\n{card}\n.temp 127\n.ac lin 1 {frequency} {frequency}"
            ))
        };
        let thermal = run(thermal)?;
        let explicit = run(explicit)?;
        close(
            at(&thermal, "v(p)", 0)?,
            at(&explicit, "v(p)", 0)?,
            2e-12,
            1e-14,
        );
    }
    for (card, cold, hot) in [
        (
            "c1 p 0 2u pn_rseries=5 pn_rparallel=20 pn_lseries=3m pn_gseries_ac=.05 pn_gseries_noise=1 pn_cparallel=1u pn_storage_tc=.01",
            1.898_036_047_878_347e-10,
            2.191_526_331_574_124e-10,
        ),
        (
            "l1 p 0 3m pn_rseries=5 pn_rparallel=20 pn_cparallel=1u pn_storage_tc=.01 pn_storage_tnom=27",
            1.793_036_704_573_182e-10,
            2.070_291_107_454_709e-10,
        ),
    ] {
        // Noise scales thermally at fixed storage: explicit nominal reference
        // follows the local temperature, preserving the unadjusted value.
        for (local, expected) in [(27., cold), (127., hot)] {
            let plot = simulate(&format!(
                "v1 s 0 ac 1\nr1 s p 10 noisy=0\n{card} temp={local} pn_storage_tnom={local}\n.temp 127\n.noise v(p) v1 lin 2 10k 20k"
            ))?;
            close(
                at(&plot, "onoise_spectrum", 0)?,
                Complex::real(expected),
                3e-4,
                1e-22,
            );
        }
    }
    Ok(())
}

#[test]
fn mutual_base_selection_is_independent_of_contextual_self_storage() -> SpiceResult<()> {
    let common = "v1 s 0 ac 1\nr1 s p 10\nl2 q 0 12m pn_rseries=0 temp=27 pn_storage_tc=.01 pn_storage_tnom=27\nk1 l1 l2 .5\nr2 q 0 100\n.temp 127\n.ac lin 1 100 100";
    for (selector, expected) in [
        (
            "pn_coupling_nominal=1",
            Complex::new(0.073_795_783_759_328_81, 0.159_067_361_618_906_8),
        ),
        (
            "pn_coupling_nominal=0",
            Complex::new(0.103_739_768_787_933_6, 0.224_426_614_648_054_6),
        ),
    ] {
        let plot = simulate(&format!(
            "{common}\nl1 p 0 3m pn_rseries=0 pn_storage_tc=.01 pn_storage_tnom=27 {selector}"
        ))?;
        close(at(&plot, "v(q)", 0)?, expected, 2e-8, 1e-10);
    }
    let invalid = simulate(&format!(
        "{common}\nl1 p 0 3m pn_rseries=0 pn_storage_tc=-.01 pn_storage_tnom=27 pn_coupling_nominal=1"
    ));
    assert!(invalid.is_err(), "nonzero mutual with zero self storage");
    Ok(())
}

#[test]
fn exact_initial_history_uses_the_adjusted_storage_coefficient() -> SpiceResult<()> {
    for (card, drive, name, final_value, initial, tau, end, step) in [
        (
            "c1 p 0 2u ic=.5 pn_rseries=0 pn_storage_tc=.01 pn_exact_ic=1",
            "10",
            "v(p)",
            2.0_f64,
            0.5,
            40e-6,
            "80u",
            "100n",
        ),
        (
            "l1 p 0 3m ic=.05 pn_rseries=0 pn_storage_tc=.01 pn_exact_ic=1",
            "10",
            "i(l1)",
            0.2,
            0.05,
            600e-6,
            "1200u",
            "1u",
        ),
    ] {
        let plot = simulate(&format!(
            "v1 s 0 2\nr1 s p {drive}\n{card}\n.temp 127\n.tran {step} {end} 0 {step}"
        ))?;
        for index in 1..plot.point_count() {
            let time = at(&plot, "time", index)?.re;
            let expected = (initial - final_value).mul_add((-time / tau).exp(), final_value);
            close(at(&plot, name, index)?, Complex::real(expected), 2e-4, 1e-6);
        }
    }
    Ok(())
}

#[test]
fn malformed_or_nonfinite_contextual_recipes_fail_even_when_removed() {
    for card in [
        "c1 p 0 1u pn_storage_tc=(1,)",
        "c1 p 0 1u pn_storage_tc=.01 pn_storage_tnom=-300",
        "c1 p 0 1u m=0 pn_storage_tc=.01 pn_storage_tnom=-300",
        "c1 p 0 1u pn_storage_tc=1e308 1e308 1e308",
        "c1 p 0 1u pn_coupling_nominal=1",
        "l1 p 0 1m m=0 pn_coupling_nominal=2",
    ] {
        assert!(
            simulate(&format!("v1 p 0 1\n{card}\n.temp 127\n.op")).is_err(),
            "{card}"
        );
    }
}

#[test]
#[expect(
    clippy::literal_string_with_formatting_args,
    reason = "braced expressions are SPICE fixture syntax, not Rust format arguments"
)]
fn candidate_vector_rebinding_is_transactional_and_matches_fresh_elaboration() -> SpiceResult<()> {
    use ngspice_rs::{
        analysis::optimization::parameters::CircuitParameterPlan, netlist::eval::EvalBudget,
    };
    let body = "v1 s 0 2 ac 1\nr1 s p 10\nc1 p 0 2u pn_storage_tc={tc} {quadratic} pn_gterminal_positive_storage_dc=1e-12\n.temp 127\n.ac lin 1 10k 10k";
    let source = parse(&format!(".param tc=.01 quadratic=0\n{body}"))?;
    let plan = CircuitParameterPlan::new(source, &["tc", "quadratic"])?;
    let mut session = plan.session()?;
    for (linear, quadratic) in [
        (0.01, 0.),
        (-0.01, 0.),
        (-0.02, 0.),
        (-0.02, 0.0002),
        (0.01, 0.),
    ] {
        session.update(&[linear, quadratic], &mut EvalBudget::default())?;
        let model = session.model_context();
        let storage = session
            .circuit_mut()
            .device("c1")
            .ok_or_else(|| SpiceError::circuit("missing candidate primary"))?
            .storage_element(&model)
            .ok_or_else(|| SpiceError::circuit("missing candidate storage"))??;
        let independent = parse(&format!(".param tc={linear} quadratic={quadratic}\n{body}"))?;
        let config = RunConfig::from_netlist(&independent)?;
        let independent = config.circuit(&independent)?;
        let expected = independent
            .device("c1")
            .ok_or_else(|| SpiceError::circuit("missing independent primary"))?
            .storage_element(&model)
            .ok_or_else(|| SpiceError::circuit("missing independent storage"))??;
        close(
            Complex::real(storage.value),
            Complex::real(expected.value),
            1e-12,
            1e-18,
        );
    }
    assert!(
        session
            .update(&[f64::NAN, 0.], &mut EvalBudget::default())
            .is_err()
    );
    let model = session.model_context();
    let storage = session
        .circuit_mut()
        .device("c1")
        .ok_or_else(|| SpiceError::circuit("missing stable primary"))?
        .storage_element(&model)
        .ok_or_else(|| SpiceError::circuit("missing stable storage"))??;
    close(
        Complex::real(storage.value),
        Complex::real(4e-6),
        1e-12,
        1e-18,
    );
    Ok(())
}

#[test]
fn terminal_damping_can_remain_active_during_soft_voltage_bias() -> SpiceResult<()> {
    for (card, expected) in [
        (
            "c1 p 0 1e9 ic=.5 pn_rseries=5 pn_terminal_bias_op=.2 pn_gterminal_dc=.001 pn_gterminal_during_bias=1",
            0.996_677_740_863_787_4,
        ),
        (
            "c1 p 0 1e9 ic=.5 pn_rseries=5 pn_terminal_bias_op=.2 pn_storage_tc=.01 pn_gterminal_positive_storage_dc=1e-12 pn_gterminal_during_bias=1",
            0.993_377_483_443_708_7,
        ),
        (
            "c1 p 0 1e9 ic=.5 pn_rseries=5 pn_terminal_bias_op=.2 pn_gterminal_dc=.001 m=3 pn_gterminal_during_bias=1",
            0.990_099_009_900_990_1,
        ),
        (
            "c1 p 0 1e9 ic=.5 pn_rseries=5 pn_terminal_bias_op=.2 pn_rparallel=20",
            1.,
        ),
        (
            "c1 p 0 1e9 ic=.5 pn_rseries=5 pn_terminal_bias_op=.2 pn_gterminal_dc=.001",
            1.,
        ),
    ] {
        let plot = simulate(&format!("v1 s 0 2\nr1 s p 10\n{card}\n.temp 127\n.op"))?;
        close(at(&plot, "v(p)", 0)?, Complex::real(expected), 2e-9, 1e-12);
    }
    Ok(())
}

#[test]
fn signed_zero_and_high_order_factors_keep_the_primary_storage() -> SpiceResult<()> {
    for (card, expected) in [
        ("2u pn_storage_tc=-.01", "0"),
        ("2u pn_storage_tc=-.02", "-2u"),
        ("-2u pn_storage_tc=-.02", "2u"),
        ("2u pn_storage_tc=(0 0 0 0 0 0 0 1e-16)", "4u"),
        (
            "2u pn_storage_tc=(.01 .0001 .000001) pn_storage_tc=.02",
            "6u",
        ),
        ("2u pn_storage_tc=(.01 .0001) pn_storage_tc=()", "2u"),
        ("2u m=-2 pn_storage_tc=.01", "-8u"),
    ] {
        let deck = |value: &str| {
            format!(
                "v1 s 0 ac 1\nr1 s p 10\nc1 p 0 {value} pn_rseries=0\n.temp 127\n.ac lin 1 10k 10k"
            )
        };
        close(
            at(&simulate(&deck(card))?, "v(p)", 0)?,
            at(&simulate(&deck(expected))?, "v(p)", 0)?,
            2e-8,
            1e-10,
        );
    }
    Ok(())
}

#[test]
fn direct_primary_sweeps_rebind_derived_conductance_without_reelaboration() -> SpiceResult<()> {
    let plot = simulate(
        "v1 s 0 2\nr1 s p 10\nc1 p 0 1e9 pn_storage_tc=.01 pn_gterminal_positive_storage_dc=1e-12\n.temp 127\n.dc @c1[capacitance] -1e9 1e9 1e9",
    )?;
    assert_eq!(plot.point_count(), 3);
    for (row, want) in [2., 2., 1.960_784_313_725_49].into_iter().enumerate() {
        close(at(&plot, "v(p)", row)?, Complex::real(want), 2e-9, 1e-12);
    }
    let plot = simulate(
        "v1 s 0 2\nr1 s p 10\nl1 p 0 1e-10 pn_rseries=5 pn_storage_tc=.01 pn_storage_tnom=27 pn_gterminal_positive_nominal_inverse_dc=1e-12\n.temp 127\n.dc @l1[inductance] 1e-10 3e-10 1e-10",
    )?;
    assert_eq!(plot.point_count(), 3);
    for (row, nominal) in [1e-10, 2e-10, 3e-10].into_iter().enumerate() {
        let want = 2. / (oracle_math::add_product(1., 10., 1. / 5. + 1e-12 / nominal));
        close(at(&plot, "v(p)", row)?, Complex::real(want), 2e-9, 1e-12);
    }
    Ok(())
}

#[test]
fn inverse_nominal_leakage_follows_base_sign_and_copy_scaling() -> SpiceResult<()> {
    for (base, m, tc, expected) in [
        (1e-10, 1., 0.01, 0.645_161_290_322_580_5),
        (1e-10, 1., -0.01, 0.645_161_290_322_580_5),
        (1e-10, 1., -0.02, 0.645_161_290_322_580_5),
        (-1e-10, 1., -0.02, 0.666_666_666_666_666_6),
        // The inverse of aggregate L scales by the number of copies;
        // series resistance is also scaled, exactly once.
        (1e-10, 2., 0.01, 2. / 5.2),
        (
            -1e-10,
            -1.,
            0.01,
            2. / (oracle_math::add_product(1., 10., -0.2 + 0.01)),
        ),
    ] {
        let plot = simulate(&format!(
            "v1 s 0 2\nr1 s p 10\nl1 p 0 {base} m={m} pn_rseries=5 pn_storage_tc={tc} pn_storage_tnom=27 pn_gterminal_positive_nominal_inverse_dc=1e-12\n.temp 127\n.op"
        ))?;
        close(at(&plot, "v(p)", 0)?, Complex::real(expected), 2e-9, 1e-12);
    }
    let invalid = simulate(
        "v1 p 0 2\nl1 p 0 0 pn_rseries=5 pn_storage_tc=.01 pn_gterminal_positive_nominal_inverse_dc=1e-12\n.op",
    );
    assert!(
        invalid.is_err(),
        "nonzero inverse coefficient requires nonzero nominal storage"
    );
    Ok(())
}

#[test]
fn derived_damping_changes_physical_transient_and_ac_but_not_noise_generators() -> SpiceResult<()> {
    let network = "r1 s p 10\nc1 p 0 2u ic=.5 pn_storage_tc=.01 pn_exact_ic=1 pn_gterminal_positive_storage_dc=1e4 pn_gterminal_positive_storage_ac=1e4 pn_gterminal_positive_storage_tran=1e4\n.temp 127";
    let plot = simulate(&format!("v1 s 0 2\n{network}\n.tran 100n 100u 0 100n"))?;
    let final_value = 2. / 1.4;
    let tau = 4e-6 / 0.14;
    for row in 1..plot.point_count() {
        let t = at(&plot, "time", row)?.re;
        let want = (0.5_f64 - final_value).mul_add((-t / tau).exp(), final_value);
        close(at(&plot, "v(p)", row)?, Complex::real(want), 2e-4, 1e-6);
    }
    let derived = simulate(&format!(
        "v1 s 0 ac 1\n{network}\n.noise v(p) v1 lin 2 10k 20k"
    ))?;
    let explicit = simulate(
        "v1 s 0 ac 1\nr1 s p 10\nc1 p 0 4u pn_gterminal_ac=.04\n.temp 127\n.noise v(p) v1 lin 2 10k 20k",
    )?;
    close(
        at(&derived, "onoise_spectrum", 0)?,
        at(&explicit, "onoise_spectrum", 0)?,
        2e-12,
        1e-23,
    );
    Ok(())
}

#[test]
fn sensitivity_includes_dependent_conductance_at_the_owning_primary() -> SpiceResult<()> {
    let dc = simulate(
        "v1 s 0 2\nr1 s p 10\nc1 p 0 1e9 pn_storage_tc=.01 pn_gterminal_positive_storage_dc=1e-12\n.temp 127\n.sens v(p) c1 physical",
    )?;
    let expected = -2. * 10. * 2e-12 / (1.02_f64 * 1.02);
    close(at(&dc, "v(c1)", 0)?, Complex::real(expected), 1e-6, 1e-18);
    let ac = simulate(
        "v1 s 0 ac 1\nr1 s p 10\nc1 p 0 2u pn_storage_tc=.01 pn_gterminal_positive_storage_ac=1e4\n.temp 127\n.sens v(p) c1 physical ac lin 1 1k 1k",
    )?;
    let omega = std::f64::consts::TAU * 1e3;
    let denominator = Complex::new(1.4, 10. * omega * 4e-6);
    let expected = Complex::new(-2e5, -20. * omega) / (denominator * denominator);
    close(at(&ac, "v(c1)", 0)?, expected, 1e-6, 1e-6);
    Ok(())
}

#[test]
fn sensitivity_uses_occurrence_nominal_temperatures_and_correct_mutual_basis() -> SpiceResult<()> {
    let deck = |resistance| {
        format!(
            "v1 s 0 ac 1\nr1 s p 10\nl1 p 0 3m pn_storage_tc=.01 pn_storage_tnom=27 pn_coupling_nominal=1\nl2 q 0 12m pn_storage_tc=.01 pn_storage_tnom=50 temp=50 pn_coupling_nominal=1\nk1 l1 l2 .5\nr2 q 0 {resistance}\n.temp 127"
        )
    };
    let sens = simulate(&format!(
        "{}\n.sens v(q) r2 physical ac lin 1 100 100",
        deck(100.)
    ))?;
    let positive = simulate(&format!("{}\n.ac lin 1 100 100", deck(100.01)))?;
    let negative = simulate(&format!("{}\n.ac lin 1 100 100", deck(99.99)))?;
    let expected = (at(&positive, "v(q)", 0)? - at(&negative, "v(q)", 0)?) / Complex::real(0.02);
    close(at(&sens, "v(r2)", 0)?, expected, 1e-6, 1e-10);
    Ok(())
}

#[test]
fn physical_winding_sensitivity_tracks_both_self_and_mutual_terms() -> SpiceResult<()> {
    for selector in [0, 1] {
        let deck = |l: f64, k: f64| {
            format!(
                "v1 s 0 ac 1\nr1 s p 10\nl1 p 0 {l} pn_storage_tc=.01 pn_storage_tnom=27 pn_coupling_nominal={selector}\nl2 q 0 12m pn_storage_tc=.01 pn_storage_tnom=50 temp=50 pn_coupling_nominal={selector}\nk1 l1 l2 {k}\nr2 q 0 100\n.temp 127"
            )
        };
        let sens = simulate(&format!(
            "{}\n.sens v(q) l1 k1 physical ac lin 1 100 100",
            deck(0.003, 0.5)
        ))?;
        for (name, positive, negative, step) in [
            ("l1", deck(0.003_000_03, 0.5), deck(0.002_999_97, 0.5), 3e-8),
            ("k1", deck(0.003, 0.50001), deck(0.003, 0.49999), 1e-5),
        ] {
            let up = simulate(&format!("{positive}\n.ac lin 1 100 100"))?;
            let down = simulate(&format!("{negative}\n.ac lin 1 100 100"))?;
            let expected = (at(&up, "v(q)", 0)? - at(&down, "v(q)", 0)?) / Complex::real(2. * step);
            close(at(&sens, &format!("v({name})"), 0)?, expected, 1e-6, 1e-9);
        }
    }
    Ok(())
}

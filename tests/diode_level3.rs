//! Native LEVEL=3 diode setup and charge against independent ngspice-47
//! measurements. See `docs/port/M4_NONLINEAR.md` for the geometry conventions.

use ngspice_conformance::arithmetic as oracle_math;

use ngspice_rs::{
    analysis::{AnalysisInput, Plot, RunConfig},
    netlist::{Parser, source::parse_deck_text},
    primitives::AnalysisKind,
};
use std::path::Path;

fn simulate(body: &str, observations: &[String]) -> anyhow::Result<Plot> {
    let source = format!("Level 3 witness\n{body}\n.end\n");
    let netlist = Parser::new().parse_deck(&parse_deck_text(Path::new("diode.cir"), &source))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    circuit.set_observations(observations)?;
    Ok(config
        .plan_for(&netlist.analyses[0])?
        .run(&mut circuit, &config.context())?)
}

fn close(got: f64, expected: f64, relative: f64, absolute: f64) {
    assert!(
        (got - expected).abs() <= oracle_math::product_add(relative, expected.abs(), absolute),
        "{got:.17e} != {expected:.17e}"
    );
}

const GEOMETRY: &str = "V1 a 0 dc 0 ac 1\nV2 b 0 dc 0 ac 1\n\
    D1 a 0 dm w=2 l=3 m=2 lm=4 wm=5 lp=6 wp=7\n\
    D2 b 0 dm area=6 pj=10 m=2\n\
    .model dm d(level=3 is=1e-14 n=1 cjo=1p cjsw=2p xom=10000 xoi=20000 xm=.2 xp=.3 xw=.5 lm=1 wm=2 lp=3 wp=4)\n\
    .option scale=0.1";

#[test]
fn setup_geometry_and_overlap_match_c_ac() -> anyhow::Result<()> {
    // C DIOsetup: w/l override AREA/PJ only as a pair. A model's
    // overlap dimensions are used independently when an instance omits them.
    let op = simulate(
        &format!("{GEOMETRY}\n.op"),
        &[
            "@d1[area]".into(),
            "@d1[pj]".into(),
            "@d2[area]".into(),
            "@d2[pj]".into(),
        ],
    )?;
    for (name, expected) in [
        ("@d1[area]", 0.0875),
        ("@d1[pj]", 1.2),
        ("@d2[area]", 6.),
        ("@d2[pj]", 10.),
    ] {
        close(op.value(name, 0).unwrap().re, expected, 1e-14, 0.);
    }
    let ac = simulate(&format!("{GEOMETRY}\n.ac lin 3 1k 3k"), &[])?;
    assert_eq!(ac.point_count(), 3);
    for (row, factor) in [1., 2., 3.].into_iter().enumerate() {
        for (name, g, b) in [
            (
                "i(v1)",
                -1.067_659_215_744_467e-12,
                -0.377_522_195_277_839_6,
            ),
            (
                "i(v2)",
                -5.639_489_079_620_592e-12,
                -0.143_198_388_939_736_66,
            ),
        ] {
            let actual = ac.value(name, row).unwrap();
            close(actual.re, g, 1e-12, 1e-19);
            close(actual.im, b * factor, 1e-12, 1e-15);
        }
    }
    Ok(())
}

#[test]
fn reverse_breakdown_scales_area_at_each_temperature() -> anyhow::Result<()> {
    let plot = simulate(
        "v1 a 0 -5\nv2 b 0 -5\nd1 a 0 dm3 area=2 m=3\nd2 b 0 dm1 area=2 m=3\n\
        .model dm3 d(level=3 is=1e-14 n=1 bv=5 ibv=1m nbv=1.3 tcv=.001)\n\
        .model dm1 d(level=1 is=1e-14 n=1 bv=5 ibv=1m nbv=1.3 tcv=.001)\n\
        .options reltol=1e-10 abstol=1e-16 vntol=1e-13\n.dc temp 27 77 25",
        &[],
    )?;
    let expected = [
        (5.999_999_995_436_878e-3, 2.999_999_995_382_807e-3),
        (1.191_860_656_306_276_1e-2, 5.959_302_975_968_139e-3),
        (2.146_522_909_306_147_8e-2, 1.073_260_357_108_019e-2),
    ];
    for (row, (level3, level1)) in expected.into_iter().enumerate() {
        close(plot.value("i(v1)", row).unwrap().re, level3, 1e-9, 1e-15);
        close(plot.value("i(v2)", row).unwrap().re, level1, 1e-9, 1e-15);
    }
    Ok(())
}

#[test]
fn overlap_charge_integrates_in_transient() -> anyhow::Result<()> {
    let plot = simulate(
        "v1 a 0 PWL(0 0 1u 0 2u 0.1 3u 0.1)\n\
        d1 a 0 dm\n.model dm d(level=3 wm=10u lm=20u xom=100 wp=5u lp=30u xoi=200)\n\
        .options reltol=1e-10 abstol=1e-16 vntol=1e-13\n.tran 10n 3u 0 10n",
        &[],
    )?;
    // Independent plate-capacitor equation, exact vacuum permittivity
    // convention used by the C reference. Ramp interior avoids breakpoints.
    let eps = 3.9 / (4. * std::f64::consts::PI * 1e-7 * 299_792_458_f64.powi(2));
    let capacitance = eps * (200e-12 / 1e-8 + 150e-12 / 2e-8);
    let mut ramp_points = 0;
    let mut ramp_residual = 0.;
    let mut plateau_points = 0;
    for row in 0..plot.point_count() {
        let t = plot.value("time", row).unwrap().re;
        let v = plot.value("v(a)", row).unwrap().re;
        let i = plot.value("i(v1)", row).unwrap().re;
        let dc = oracle_math::product_add(
            1e-14,
            (v / (1.380_648_52e-23 / 1.602_176_620_8e-19 * 300.15)).exp_m1(),
            1e-12 * v,
        );
        if (1.2e-6..1.8e-6).contains(&t) {
            // The independent C trapezoidal waveform has a 3.0596 fA
            // alternating residual about this exact ramp current. Check
            // its envelope as well as the integrated mean below.
            close(
                i,
                -(oracle_math::add_product(dc, capacitance, 1e5)),
                0.,
                3.1e-15,
            );
            ramp_residual += oracle_math::add_product(i + dc, capacitance, 1e5);
            ramp_points += 1;
        } else if (2.2e-6..2.8e-6).contains(&t) {
            close(i, -dc, 1e-5, 1e-15);
            plateau_points += 1;
        }
    }
    assert!(ramp_points > 10 && plateau_points > 10);
    // At most one uncompensated trapezoidal oscillation.
    assert!(ramp_residual.abs() <= 3.2e-15);
    Ok(())
}

#[test]
fn prepared_hspice_diode_executes_native_level_three() -> anyhow::Result<()> {
    use ngspice_rs_preprocess::{
        Cancellation, InputFormat, Options, Request, SourceInput, prepare,
    };
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("source.sp");
    std::fs::write(
        &source,
        "HSPICE diode\nV1 a 0 0.6\nD1 a 0 dm area=2\n.model dm D(IS=1e-14 N=1)\n.op\n.end\n",
    )?;
    let bundle = prepare(
        &Request {
            format: InputFormat::HspiceDeck,
            input: SourceInput::File(source),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )?;
    for artifact in bundle.artifacts() {
        std::fs::write(dir.path().join(&artifact.filename), &artifact.bytes)?;
    }
    let n = Parser::new().parse_file(dir.path().join(&bundle.primary.filename))?;
    let config = RunConfig::from_netlist(&n)?;
    let mut circuit = config.circuit(&n)?;
    let got = config
        .plan(AnalysisInput::new(AnalysisKind::OperatingPoint))?
        .run(&mut circuit, &config.context())?;
    let expected = simulate(
        "V1 a 0 0.6\nD1 a 0 dm area=2\n.model dm D(level=3 IS=1e-14 N=1)\n.temp 25\n.option tnom=25\n.op",
        &[],
    )?;
    close(
        got.value("i(v1)", 0).unwrap().re,
        expected.value("i(v1)", 0).unwrap().re,
        1e-10,
        1e-15,
    );
    Ok(())
}

#[test]
fn overlap_changes_noise_transfer_not_the_physical_generators() -> anyhow::Result<()> {
    let plot = simulate(
        "v1 in 0 dc -1 ac 1\nr1 in out 100k\nd1 out 0 dm w=2 l=3 m=2\n\
        .model dm d(level=3 is=1e-14 n=1 cjo=1p cjsw=2p lm=1 wm=2 lp=3 wp=4 xom=10000 xoi=20000 xm=.2 xp=.3 xw=.5)\n\
        .option scale=0.1 reltol=1e-10\n.temp 67\n.noise v(out) v1 lin 3 1k 3k",
        &[],
    )?;
    for (row, want) in [
        3.026_705_027_771_285e-12,
        1.513_352_516_653_202_2e-12,
        1.008_901_678_110_475_6e-12,
    ]
    .into_iter()
    .enumerate()
    {
        close(
            plot.value("onoise_spectrum", row).unwrap().re,
            want,
            1e-7,
            1e-20,
        );
        close(
            plot.value("inoise_spectrum", row).unwrap().re,
            4.334_183_717_527_856e-8,
            1e-7,
            1e-16,
        );
    }
    Ok(())
}

#[test]
#[expect(
    clippy::literal_string_with_formatting_args,
    reason = "braced expressions are SPICE fixture syntax, not Rust format arguments"
)]
fn candidate_geometry_and_model_rebinding_matches_fresh_setup() -> anyhow::Result<()> {
    use ngspice_rs::analysis::optimization::parameters::CircuitParameterPlan;
    use ngspice_rs::netlist::eval::EvalBudget;
    let source = "Candidate geometry\n.param width=2 oxide=10000\n\
        v1 a 0 dc 0 ac 1\nd1 a 0 dm w={width} l=3 m=2 wm={width} lm=4\n\
        .model dm d(level=3 is=1e-14 cjo=1p xom={oxide} xw=.5 xm=.2)\n.option scale=.1\n.ac lin 3 1k 3k\n.end\n";
    let n = Parser::new().parse_deck(&parse_deck_text(Path::new("candidate.cir"), source))?;
    let request = RunConfig::from_netlist(&n)?.plan_for(&n.analyses[0])?;
    let parameters = CircuitParameterPlan::new(n, &["width", "oxide"])?;
    let mut session = parameters.session()?;
    let mut budget = EvalBudget::default();
    for (width, oxide) in [(2., 10000.), (5., 5000.), (2., 10000.)] {
        session.update(&[width, oxide], &mut budget)?;
        let context = session.analysis_context();
        let actual = request.run(session.circuit_mut(), &context)?;
        let expected = simulate(
            &format!(
                "v1 a 0 dc 0 ac 1\nd1 a 0 dm w={width} l=3 m=2 wm={width} lm=4\n\
            .model dm d(level=3 is=1e-14 cjo=1p xom={oxide} xw=.5 xm=.2)\n.option scale=.1\n.ac lin 3 1k 3k"
            ),
            &[],
        )?;
        for row in 0..3 {
            let got = actual.value("i(v1)", row).unwrap();
            let want = expected.value("i(v1)", row).unwrap();
            close(got.re, want.re, 1e-12, 1e-19);
            close(got.im, want.im, 1e-12, 1e-19);
        }
    }
    Ok(())
}

#[test]
fn written_geometry_defaults_and_omitted_oxide_match_c() -> anyhow::Result<()> {
    let deck = "v1 a 0 dc 0 ac 1\nv2 b 0 0\nv3 c 0 0\nv4 d 0 0\n\
        d1 a 0 dm\nd2 b 0 dm w=4\nd3 c 0 dm l=6\nd4 d 0 dm w=4 l=6 area=99 pj=88\n\
        .model dm d(level=3 area=3 pj=4 wm=1 lm=2 wp=3 lp=4 xw=.5)\n.option scale=.1";
    let observations = (1..=4)
        .flat_map(|d| ["area", "pj"].map(|p| format!("@d{d}[{p}]")))
        .collect::<Vec<_>>();
    let op = simulate(&format!("{deck}\n.op"), &observations)?;
    for (name, expected) in observations
        .iter()
        .zip([3., 4., 1., 0., 1., 0., 0.2925, 2.2])
    {
        close(op.value(name, 0).unwrap().re, expected, 1e-14, 0.);
    }
    let ac = simulate(&format!("{deck}\n.ac lin 3 1k 3k"), &[])?;
    close(
        ac.value("i(v1)", 0).unwrap().im,
        -3.037_534_653_026_377_7e-12,
        1e-12,
        1e-23,
    );
    Ok(())
}

#[test]
fn degenerate_geometry_uses_single_instance_area_floor() -> anyhow::Result<()> {
    // Measured with the pinned C reference. Zero width triggers the
    // area fallback, but does not change perimeter or multiply geometry.
    let deck = "v1 a 0 0\nv2 b 0 0\nv3 c 0 0\n\
        d1 a 0 dm w=0 l=3 m=2\nd2 b 0 dm w=0 l=3 m=3\n\
        d3 c 0 dm w=2 l=3 m=3\n.model dm d(level=3 is=1e-14)\n\
        .option scale=.1\n.op";
    let observations = (1..=3)
        .flat_map(|d| ["area", "pj"].map(|p| format!("@d{d}[{p}]")))
        .collect::<Vec<_>>();
    let op = simulate(deck, &observations)?;
    for (name, expected) in observations.iter().zip([1., 0.6, 1., 0.6, 0.06, 1.]) {
        close(op.value(name, 0).unwrap().re, expected, 1e-14, 0.);
    }
    Ok(())
}

#[test]
fn native_geometry_sweep_rebuilds_setup() -> anyhow::Result<()> {
    let deck = "V1 a 0 0.6\nD1 a 0 dm w=2 l=3 m=2\n.model dm d(level=3 is=1e-14 n=1 xw=.5)\n.option scale=.1 reltol=1e-10";
    let sweep = simulate(&format!("{deck}\n.dc @d1[w] 2 4 2"), &[])?;
    // ngspice-47 does not accept @device in .dc. These are independently
    // measured OP currents from fresh decks at each geometry.
    for (row, want) in [-2.077_593_566_777_378_7e-5, -3.739_668_372_199_274e-5]
        .into_iter()
        .enumerate()
    {
        close(sweep.value("i(v1)", row).unwrap().re, want, 1e-9, 1e-15);
    }
    // Multiple setters on one device must retain the written recipe rather
    // than apply the next geometry change to already-scaled AREA/PJ.
    let sweep = simulate(&format!("{deck}\n.dc @d1[w] 2 4 2 @d1[m] 2 3 1"), &[])?;
    for (row, (w, m, reference)) in [
        (2, 2, -2.077_593_566_777_378_7e-5),
        (4, 2, -3.739_668_372_199_274e-5),
        (2, 3, -3.116_390_320_166_066_5e-5),
        (4, 3, -5.609_502_528_298_917_4e-5),
    ]
    .into_iter()
    .enumerate()
    {
        close(
            sweep.value("i(v1)", row).unwrap().re,
            reference,
            1e-9,
            1e-15,
        );
        let fresh = simulate(
            &format!(
                "V1 a 0 0.6\nD1 a 0 dm w={w} l=3 m={m}\n.model dm d(level=3 is=1e-14 n=1 xw=.5)\n.option scale=.1 reltol=1e-10\n.op"
            ),
            &[],
        )?;
        close(
            sweep.value("i(v1)", row).unwrap().re,
            fresh.value("i(v1)", 0).unwrap().re,
            1e-9,
            1e-15,
        );
    }
    Ok(())
}

#[test]
fn initialized_overlap_discharge_matches_physical_time_constant() -> anyhow::Result<()> {
    // Both the diode initial voltage and its enclosing node hint are
    // provided. The C reference's diode IC alone does not impose a node
    // voltage in this isolated UIC deck.
    let plot = simulate(
        "r1 a 0 1k\nd1 a 0 dm ic=.1\n.ic v(a)=.1\n\
         .model dm d(level=3 is=1e-30 wm=100u lm=100u xom=100)\n\
         .options reltol=1e-9 abstol=1e-16 vntol=1e-13 method=gear\n\
         .tran .1n 150n 0 .1n uic",
        &[],
    )?;
    let capacitance = 3.9 / (4. * std::f64::consts::PI * 1e-7 * 299_792_458_f64.powi(2));
    let tau = capacitance / (1e-3 + 1e-12);
    for row in 0..plot.point_count() {
        let t = plot.value("time", row).unwrap().re;
        // The independent C Gear2 witness has max relative integration
        // error 1.212e-5 against this analytic discharge, with .1 ns cap.
        close(
            plot.value("v(a)", row).unwrap().re,
            0.1 * (-t / tau).exp(),
            1.3e-5,
            1e-15,
        );
    }
    assert!(plot.point_count() > 1000);
    Ok(())
}

//! #228: physical current, reported current and excitation/control identities.

use ngspice_conformance::arithmetic as oracle_math;

use std::{fmt::Write as _, path::Path};

use ngspice_rs::{
    analysis::{AnalysisContext, AnalysisInput, Plot, PointSink, RunConfig},
    devices::Circuit,
    netlist::{Parser, source::parse_deck_text},
    primitives::{AnalysisKind, Complex, SpiceResult},
};

fn circuit(text: &str) -> SpiceResult<Circuit> {
    let deck = parse_deck_text(Path::new("network.cir"), text);
    let netlist = Parser::new().parse_deck(&deck)?;
    let config = RunConfig::from_netlist(&netlist)?;
    config.circuit(&netlist)
}

fn close(got: Complex, want: Complex, relative: f64, absolute: f64) {
    let error = (got - want).magnitude();
    assert!(
        error <= oracle_math::add_product(absolute, relative, want.magnitude()),
        "{got:?} != {want:?}; error {error:e}"
    );
}

fn run(circuit: &mut Circuit, kind: AnalysisKind, arguments: &[&str]) -> SpiceResult<Plot> {
    circuit.finalize()?;
    AnalysisInput::with_arguments(kind, arguments.iter().copied())
        .resolve()?
        .run(circuit, &AnalysisContext::default())
}

/// `LTspice` 24.0.12, four multiplicities, each with resistor/capacitor/both
/// parallel parasitics, 3 AC frequencies, OP, 3 DC points. The reference
/// columns are terminal voltage, current through the driving resistor, and
/// reported storage current (real/imag pairs).
#[test]
fn independent_oracle_distinguishes_physical_and_reported_currents() -> SpiceResult<()> {
    let mut deck = String::from("storage reporting\n");
    for family in ['l', 'c'] {
        for (m_name, m) in [("1", 1.), ("2", 2.), ("3", 3.), ("p5", 0.5)] {
            for par in ["r", "c", "rc"] {
                let s = format!("{family}{m_name}{par}");
                let value = if family == 'l' { "3m" } else { "2u" };
                let rp = if par.contains('r') { "100" } else { "0" };
                let cp = if par.contains('c') { "1u" } else { "0" };
                let factor = if family == 'l' { m - 1. } else { 0. };
                writeln!(deck, "v{s} s{s} 0 dc 1 ac 1\nr{s} s{s} p{s} 2\n{family}{s} p{s} 0 {value} m={m} pn_rseries=5 pn_rparallel={rp} pn_cparallel={cp} pn_report_ac_rparallel_factor={factor}").unwrap();
            }
        }
    }
    deck.push_str(".end\n");
    let mut circuit = circuit(&deck)?;
    let ac = run(
        &mut circuit,
        AnalysisKind::Ac,
        &["lin", "3", "100", "10000"],
    )?;
    let op = run(&mut circuit, AnalysisKind::OperatingPoint, &[])?;
    let dc = run(
        &mut circuit,
        AnalysisKind::DcSweep,
        &["vl3rc", "0", "1", ".5"],
    )?;
    let mut count = 0;
    for line in include_str!("fixtures/passive_network/ltspice-24.0.12-current.tsv").lines() {
        let fields: Vec<_> = line.split('\t').collect();
        let phase = fields[0];
        let point = fields[1].parse::<usize>().unwrap();
        let s = fields[2];
        let name = format!("{}{s}", &s[..1]);
        let plot = match phase {
            "ac" => &ac,
            "op" => &op,
            "dc" => &dc,
            _ => panic!("unexpected reference phase {phase}"),
        };
        for (variable, offset) in [
            (format!("v(p{s})"), 3),
            (format!("i(v{name}#port)"), 5),
            (format!("i({name})"), 7),
        ] {
            let want = Complex::new(
                fields[offset].parse().unwrap(),
                fields[offset + 1].parse().unwrap(),
            );
            let got = plot.value(&variable, point).unwrap();
            let error = (got - want).magnitude();
            assert!(
                error <= oracle_math::add_product(5e-9, 1e-9, want.magnitude()),
                "{phase} point {point}, {variable}: {got:?} != {want:?}, error {error:e}"
            );
            count += 1;
        }
    }
    assert_eq!(count, 504);
    Ok(())
}

#[test]
fn source_control_uses_external_branch_without_changing_excitation_identity() -> SpiceResult<()> {
    let mut circuit = circuit(
        "source network\nv1 out 0 1 ac 1 pn_rseries=2 pn_cseries_shunt=1u pn_control=1 pn_report_ac=1\nr1 out 0 3\nf1 0 f v1 1\nrf f 0 1\nb1 b 0 v=i(v1)\n.end\n",
    )?;
    let ac = run(
        &mut circuit,
        AnalysisKind::Ac,
        &["lin", "1", "10000", "10000"],
    )?;
    let voltage = Complex::new(0.602_261_102_728_891, 0.029_988_806_345_131_71);
    let terminal = -voltage / Complex::real(3.);
    close(ac.value("v(out)", 0).unwrap(), voltage, 1e-10, 1e-12);
    for name in ["i(v1)", "i(vv1#port)", "v(f)", "v(b)"] {
        close(ac.value(name, 0).unwrap(), terminal, 1e-10, 1e-12);
    }
    let dc = run(&mut circuit, AnalysisKind::DcSweep, &["v1", "2", "2", "1"])?;
    close(
        dc.value("v(out)", 0).unwrap(),
        Complex::real(1.2),
        1e-10,
        1e-12,
    );
    Ok(())
}

#[test]
fn winding_control_is_not_the_reported_current() -> SpiceResult<()> {
    let mut circuit = circuit(
        "winding identity\nv1 drive 0 1 ac 1\nr1 drive p 2\nl1 p 0 3m m=3 pn_rseries=5 pn_rparallel=100 pn_cparallel=1u pn_report_ac_rparallel_factor=2 pn_control=0\nb1 b 0 v=i(l1)\n.end\n",
    )?;
    let ac = run(
        &mut circuit,
        AnalysisKind::Ac,
        &["lin", "1", "5050", "5050"],
    )?;
    let want = Complex::new(-0.001_964_082_964_207_116, -0.029_322_488_548_109_42);
    close(ac.value("v(b)", 0).unwrap(), want, 1e-10, 1e-12);
    close(ac.value("i(l1#intrinsic)", 0).unwrap(), want, 1e-10, 1e-12);
    close(
        ac.value("i(l1)", 0).unwrap(),
        Complex::new(0.092_062_093_390_415_73, 0.048_924_187_497_648_22),
        1e-10,
        1e-12,
    );
    Ok(())
}

#[test]
fn capacitor_primary_probe_keeps_differential_voltage_and_current_identities() -> SpiceResult<()> {
    let mut circuit = circuit(
        "capacitor identity\nv1 a 0 1 ac 1\nv2 b 0 0 ac .2\nc1 a b 2u pn_rseries=5 pn_rparallel=100 pn_cparallel=1u pn_report_ac=0 pn_report_ac_g=.03 pn_control=0\nb1 q 0 v=i(c1)\n.end\n",
    )?;
    let ac = run(
        &mut circuit,
        AnalysisKind::Ac,
        &["lin", "1", "5050", "5050"],
    )?;
    let primary = Complex::real(0.8) * Complex::new(0.018_294_118_115_039, 0.057_655_432_228_028_7);
    close(ac.value("v(q)", 0).unwrap(), primary, 1e-10, 1e-12);
    close(
        ac.value("i(c1)", 0).unwrap(),
        primary + Complex::real(0.024),
        1e-10,
        1e-12,
    );
    Ok(())
}

#[derive(Default)]
struct CurrentOnly {
    selected: Vec<usize>,
    values: Vec<Complex>,
}
impl PointSink for CurrentOnly {
    fn begin(&mut self, header: &Plot) -> SpiceResult<()> {
        self.selected = vec![header.variable_index("i(l1)").unwrap()];
        Ok(())
    }
    fn selected_columns(&self) -> Option<&[usize]> {
        Some(&self.selected)
    }
    fn point(&mut self, values: &[Complex]) -> SpiceResult<()> {
        assert_eq!(values.len(), 1);
        self.values.push(values[0]);
        Ok(())
    }
    fn end(&mut self) -> SpiceResult<()> {
        Ok(())
    }
}

#[test]
fn selected_report_columns_match_full_rows() -> SpiceResult<()> {
    let text = "selected reporting\nv1 drive 0 pulse(0 1 1u 0.1u 0.1u 20u 40u) ac 1\nr1 drive p 2\nl1 p 0 3m m=3 pn_rseries=5 pn_rparallel=100 pn_cparallel=1u pn_report_ac_rparallel_factor=2 pn_report_tran_g=.02\n.end\n";
    for (kind, args) in [
        (AnalysisKind::Ac, vec!["lin", "3", "100", "10000"]),
        (AnalysisKind::DcSweep, vec!["v1", "0", "1", ".5"]),
        (AnalysisKind::Transient, vec!["100n", "3u", "0", "100n"]),
    ] {
        let mut full = circuit(text)?;
        let mut selected = circuit(text)?;
        full.set_observations(&["i(l1)".to_owned()])?;
        selected.set_observations(&["i(l1)".to_owned()])?;
        let expected = run(&mut full, kind, &args)?;
        let plan = AnalysisInput::with_arguments(kind, args.iter().copied()).resolve()?;
        let mut sink = CurrentOnly::default();
        plan.run_into(&mut selected, &AnalysisContext::default(), &mut sink)?;
        assert_eq!(sink.values.len(), expected.point_count());
        for (index, got) in sink.values.iter().copied().enumerate() {
            close(got, expected.value("i(l1)", index).unwrap(), 1e-12, 1e-14);
        }
    }
    Ok(())
}

#[test]
fn transient_storage_network_matches_independent_switching_endpoint() -> SpiceResult<()> {
    let deck = "switching storage
.options reltol=1e-8 abstol=1e-12 vntol=1e-10
v1 s1 0 pulse(0 1 1u 0.1u 0.1u 10u 20u)
r1 s1 p1 2
l1 p1 0 3m pn_rseries=5 pn_rparallel=100 pn_cparallel=1u m=3 pn_report_ac_rparallel_factor=2
v2 s2 0 pulse(0 1 1u 0.1u 0.1u 10u 20u)
r2 s2 p2 2
c2 p2 0 2u pn_rseries=5 pn_rparallel=100 pn_cparallel=1u pn_lseries=3m pn_gseries_dc={1/(20*3)} pn_gseries_ac=.05 pn_gseries_tran={1/(20*3)} m=3 pn_report_tran=1
.tran 100n 30u 0 100n
.end
";
    let netlist = Parser::new().parse_deck(&parse_deck_text(Path::new("network.cir"), deck))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    let plot = config
        .plan_for(&netlist.analyses[0])?
        .run(&mut circuit, &config.context())?;
    let last = plot.point_count() - 1;
    close(
        plot.value("time", last).unwrap(),
        Complex::real(30e-6),
        1e-12,
        1e-14,
    );
    for (name, expected) in [
        ("v(p1)", 0.758_402_715_483_577_3),
        ("i(l1)", 0.120_798_642_258_250_8),
        ("v(p2)", 0.726_085_590_810_741_9),
        ("i(c2)", 0.136_957_204_594_637),
    ] {
        close(
            plot.value(name, last).unwrap(),
            Complex::real(expected),
            2e-5,
            2e-7,
        );
    }
    for (row, t) in plot.rows().enumerate() {
        for (report, port) in [("i(l1)", "i(vl1#port)"), ("i(c2)", "i(vc2#port)")] {
            assert_eq!(
                t[plot.variable_index(report).unwrap()],
                t[plot.variable_index(port).unwrap()],
                "row {row}"
            );
        }
    }
    Ok(())
}

#[test]
fn uic_damping_uses_transient_coefficients_without_bias_constraints() -> SpiceResult<()> {
    let text = "uic damping\nv1 s 0 1\nr1 s p 10\nc1 p 0 1u ic=0 pn_bias_tran=1000 pn_gterminal_dc=.01 pn_gterminal_tran=.03 pn_report_tran=1\n.end\n";
    let mut circuit = circuit(text)?;
    let mut input =
        AnalysisInput::with_arguments(AnalysisKind::Transient, ["100n", "100u", "0", "100n"]);
    input.uic = true;
    circuit.finalize()?;
    let plot = input
        .resolve()?
        .run(&mut circuit, &AnalysisContext::default())?;
    let last = plot.point_count() - 1;
    let equilibrium = 1. / 1.3;
    let expected = equilibrium * (1. - (-100e-6_f64 * 0.13 / 1e-6).exp());
    close(
        plot.value("v(p)", last).unwrap(),
        Complex::real(expected),
        2e-5,
        1e-7,
    );
    Ok(())
}

#[test]
fn series_inductance_shunt_supports_distinct_multiplicity_laws() -> SpiceResult<()> {
    let mut deck = String::from(
        "series shunt multiplicity\n.options reltol=1e-8 abstol=1e-12 vntol=1e-10\nv1 s 0 pulse(0 1 1u .1u .1u 10u 20u) ac 1\n",
    );
    for (index, m) in [1., 2., 3., 0.5].into_iter().enumerate() {
        let n = index + 1;
        writeln!(
            deck,
            "r{n} s p{n} 2\nc{n} p{n} 0 2u m={m} pn_rseries=5 pn_rparallel=100 pn_cparallel=1u pn_lseries=3m pn_gseries_ac=.05 pn_gseries_tran={{1/(20*{m})}}"
        )
        .unwrap();
    }
    deck.push_str(".ac lin 3 100 10000\n.tran 100n 30u 0 100n\n.end\n");
    let netlist = Parser::new().parse_deck(&parse_deck_text(Path::new("network.cir"), &deck))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.circuit(&netlist)?;
    let ac = config
        .plan_for(&netlist.analyses[0])?
        .run(&mut circuit, &config.context())?;
    let tran = config
        .plan_for(&netlist.analyses[1])?
        .run(&mut circuit, &config.context())?;
    // Independent LTspice 24.0.12 reference: each column uses a different m.
    let reference = [
        [
            (0.980_362_938_071_618_5, -0.003_628_936_428_701_225),
            (0.961_457_406_132_857, -0.006_980_919_486_193_901),
            (0.943_244_677_387_502, -0.010_079_040_871_073_39),
            (0.990_087_500_754_445_1, -0.001_850_624_543_540_288),
        ],
        [
            (0.912_849_159_430_851_1, -0.080_622_621_018_021_95),
            (0.829_608_926_562_761_9, -0.135_682_981_232_149_6),
            (0.753_716_723_442_818_8, -0.172_149_848_512_705_4),
            (0.956_293_341_009_597_5, -0.043_990_068_953_898_05),
        ],
        [
            (0.896_629_327_911_288, -0.117_545_851_045_392_2),
            (0.792_286_161_256_557_6, -0.190_938_374_085_080_4),
            (0.697_565_770_773_698_5, -0.233_304_159_814_596_7),
            (0.949_532_589_246_495_4, -0.065_103_963_107_252_85),
        ],
    ];
    for (point, row) in reference.into_iter().enumerate() {
        for (index, (re, im)) in row.into_iter().enumerate() {
            close(
                ac.value(&format!("v(p{})", index + 1), point).unwrap(),
                Complex::new(re, im),
                1e-10,
                1e-12,
            );
        }
    }
    let last = tran.point_count() - 1;
    for (index, expected) in [
        0.915_320_735_371_047_2,
        0.820_135_217_243_238_7,
        0.726_084_298_173_810_6,
        0.949_730_770_509_974_1,
    ]
    .into_iter()
    .enumerate()
    {
        close(
            tran.value(&format!("v(p{})", index + 1), last).unwrap(),
            Complex::real(expected),
            2e-5,
            2e-7,
        );
    }
    Ok(())
}

#[test]
fn physical_damping_ignores_temporary_junction_continuation() -> SpiceResult<()> {
    use ngspice_rs::{
        devices::{AnalysisMode, LoadRequest, ModelContext},
        maths::{SparseMatrix, Vector},
    };
    let mut circuit = circuit(
        "continuation damping\nv1 s 0 1\nr1 s p 10\nc1 p 0 1u pn_gterminal_dc_gmin=1e10\n.end\n",
    )?;
    let configured = ModelContext::default().with_gmin(1e-12);
    let continuation = ModelContext {
        gmin: 1e-6,
        ..configured
    };
    let normal = circuit.linear_system_with_context(&configured)?;
    let continued = circuit.linear_system_with_context(&continuation)?;
    assert_eq!(normal.a, continued.a);
    let n = circuit.unknown_count();
    let solution = Vector::zeros(n);
    let history = circuit.state_history()?;
    let stamp = |model_context| -> SpiceResult<SparseMatrix> {
        let request = LoadRequest {
            mode: AnalysisMode::OperatingPoint,
            solution: &solution,
            model_context,
            integration: None,
            history: &history,
            forcing: None,
        };
        let mut matrix = SparseMatrix::new(n, n);
        circuit.load(
            &request,
            &mut matrix,
            &mut Vector::zeros(n),
            &mut history.trial(),
        )?;
        Ok(matrix)
    };
    assert_eq!(stamp(&configured)?, stamp(&continuation)?);
    let overridden = circuit.linear_system_with_context(&configured.with_gmin(2e-12))?;
    assert_ne!(normal.a, overridden.a);
    Ok(())
}

#[test]
fn generated_probe_is_not_an_excitation_source() -> SpiceResult<()> {
    let mut circuit =
        circuit("probe identity\nv1 s 0 1\nr1 s p 2\nc1 p 0 2u pn_rseries=5\n.end\n")?;
    let system = circuit.linear_system()?;
    assert_eq!(system.sources.len(), 1);
    assert_eq!(system.sources[0].name.as_ref(), "v1");
    assert!(circuit.bind_source_target("vc1#port").is_err());
    assert!(
        run(
            &mut circuit,
            AnalysisKind::TransferFunction,
            &["v", "(", "p", ")", "vc1#port"],
        )
        .is_err()
    );
    let tf = run(
        &mut circuit,
        AnalysisKind::TransferFunction,
        &["v", "(", "p", ")", "v1"],
    )?;
    assert_eq!(tf.point_count(), 1);
    Ok(())
}

#[test]
fn series_inductor_shunt_noise_uses_frequency_domain_multiplicity() -> SpiceResult<()> {
    let mut circuit = circuit(
        "series shunt noise\nv1 s 0 ac 1\nr1 s p 2\n\
         c1 p 0 2u m=3 pn_rseries=5 pn_rparallel=100 pn_cparallel=1u \
         pn_lseries=3m pn_gseries_ac=.05 pn_gseries_tran={1/(20*3)} pn_gseries_noise=1\n.end\n",
    )?;
    let noise = run(
        &mut circuit,
        AnalysisKind::Noise,
        &["v(p)", "v1", "lin", "3", "100", "10000"],
    )?;
    for (name, reference) in [
        (
            "onoise_spectrum",
            [
                1.768_349_869_679_772e-10,
                1.580_738_710_815_81e-10,
                1.520_717_676_270_345e-10,
            ],
        ),
        (
            "inoise_spectrum",
            [
                1.874_645_005_376_138e-10,
                2.044_605_719_103_892e-10,
                2.067_466_055_045_742e-10,
            ],
        ),
    ] {
        for (index, expected) in reference.into_iter().enumerate() {
            close(
                noise.value(name, index).unwrap(),
                Complex::real(expected),
                3e-4,
                0.,
            );
        }
    }
    Ok(())
}

#[test]
fn conditional_voltage_capacitance_depends_on_expanded_electrical_consumers() -> SpiceResult<()> {
    // The prepared current operator binds device-name formals explicitly.
    // Native ngspice i(formal) intentionally does not have this semantics.
    let mut deck = String::from("conditional physical source capacitance\n");
    for index in 1..=10 {
        writeln!(
            deck,
            "v{index} out{index} 0 ac 1 pn_rseries=2 pn_ccontrol=1u pn_control=1"
        )
        .map_err(|error| ngspice_rs::primitives::SpiceError::circuit(error.to_string()))?;
        writeln!(deck, "r{index} out{index} 0 3")
            .map_err(|error| ngspice_rs::primitives::SpiceError::circuit(error.to_string()))?;
    }
    deck.push_str(".func probe(x) {branch_or_sampled_current(i(x))}\n.func nested(y) {probe(y)}\n.func direct() {branch_or_sampled_current(i(v2))}\n.func unused() {branch_or_sampled_current(i(v3))}\nb1 b1out 0 v=nested(v1)\nb2 b2out 0 v=direct()\n.save i(v3)\nf1 0 f1out v4 1\nrf1 f1out 0 1\nh1 h1out 0 v5 1\nfpoly 0 fpolyout poly(2) v6 v7 0 1 1\nrfpoly fpolyout 0 1\nb8 b8out 0 v=0*i(v8)\nb9 b9out 0 v=ternary_fcn(0,i(v9),1)\nb10 b10out 0 v=ternary_fcn(v(out1)>0,i(v10),0)\n.end\n");
    let mut circuit = circuit(&deck)?;
    let ac = run(
        &mut circuit,
        AnalysisKind::Ac,
        &["lin", "1", "10000", "10000"],
    )?;
    let sensed = Complex::new(0.602_261_102_728_891, 0.029_988_806_345_131_71);
    let unsensed = Complex::new(0.596_608_345_906_663_5, -0.044_983_209_517_697_58);
    for index in 1..=10 {
        let expected = if index == 3 { unsensed } else { sensed };
        let name = format!("v(out{index})");
        let actual = ac.value(&name, 0).ok_or_else(|| {
            ngspice_rs::primitives::SpiceError::circuit(format!("missing {name}"))
        })?;
        close(actual, expected, 1e-10, 1e-12);
    }
    Ok(())
}

#[test]
fn conditional_voltage_capacitance_is_selected_per_subcircuit_occurrence() -> SpiceResult<()> {
    let mut circuit = circuit(
        "conditional source occurrences\nx1 a cell\nx2 b cell\n.subckt cell p\nv1 p 0 ac 1 pn_rseries=2 pn_ccontrol=1u pn_control=1\nr1 p 0 3\n.ends\nb1 sense 0 v=i(x1::v1)\n.save i(x2::v1)\n.end\n",
    )?;
    let ac = run(
        &mut circuit,
        AnalysisKind::Ac,
        &["lin", "1", "10000", "10000"],
    )?;
    for (name, expected) in [
        (
            "v(a)",
            Complex::new(0.602_261_102_728_891, 0.029_988_806_345_131_71),
        ),
        (
            "v(b)",
            Complex::new(0.596_608_345_906_663_5, -0.044_983_209_517_697_58),
        ),
    ] {
        let actual = ac.value(name, 0).ok_or_else(|| {
            ngspice_rs::primitives::SpiceError::circuit(format!("missing {name}"))
        })?;
        close(actual, expected, 1e-10, 1e-12);
    }
    Ok(())
}

#[test]
fn conditional_voltage_topology_rejects_late_electrical_changes_atomically() -> SpiceResult<()> {
    use ngspice_rs::devices::{
        ControlReference, ControlledKind, ControlledSource, ModelContext, ModelResolver,
    };
    use ngspice_rs::primitives::NodeId;

    let source = Parser::new().parse_deck(&parse_deck_text(
        Path::new("network.cir"),
        "incremental source\nv1 out 0 ac 1 pn_rseries=2 pn_ccontrol=1u pn_control=1\nr1 out 0 3\n.end\n",
    ))?;
    let consumer = Parser::new().parse_deck(&parse_deck_text(
        Path::new("consumer.cir"),
        "late control\nh1 sense 0 v1 1\n.end\n",
    ))?;
    let mut existing = Circuit::from_netlist(&source)?;
    let count = existing.devices().len();
    let nodes = existing.nodes().len();
    let models = ModelResolver::new(&[])?;
    let context = ModelContext::default();
    let result = existing.add_instances(&consumer.devices, &models, &context);
    assert!(matches!(result, Err(error) if error.to_string().contains("re-elaborate")));
    assert_eq!(existing.devices().len(), count);
    assert_eq!(existing.nodes().len(), nodes);
    let out = existing
        .nodes()
        .get("out")
        .ok_or_else(|| ngspice_rs::primitives::SpiceError::circuit("missing output"))?;
    let direct = ControlledSource::current_controlled(
        "h2",
        ControlledKind::Ccvs,
        [out, NodeId::GROUND],
        ControlReference {
            name: "v1".into(),
            location: None,
        },
        1.,
    )?;
    let result = existing.add_device(Box::new(direct));
    assert!(matches!(result, Err(error) if error.to_string().contains("re-elaborate")));
    assert_eq!(existing.devices().len(), count);
    let mut reverse = Circuit::new();
    reverse.add_instances(&consumer.devices, &models, &context)?;
    reverse.add_instances(&source.devices, &models, &context)?;
    let ac = run(
        &mut reverse,
        AnalysisKind::Ac,
        &["lin", "1", "10000", "10000"],
    )?;
    close(
        ac.value("v(out)", 0)
            .ok_or_else(|| ngspice_rs::primitives::SpiceError::circuit("missing output"))?,
        Complex::new(0.602_261_102_728_891, 0.029_988_806_345_131_71),
        1e-10,
        1e-12,
    );
    Ok(())
}

#[test]
fn descendant_references_bind_at_the_containing_occurrence() -> SpiceResult<()> {
    let mut first = circuit(
        "descendant references\nx1.a a outer\nx2.b b outer\n.subckt outer p\nxinner.a p inner\n.ends\n.subckt inner p\nvdrive.a p 0 ac 1 pn_rseries=2 pn_ccontrol=1u pn_control=1\nrload p 0 3\n.ends\n.func read(x) {branch_or_sampled_current(i(x))}\nb1 sense 0 v=read(x1.a::xinner.a::vdrive.a)\n.save i(x2.b::xinner.a::vdrive.a)\n.end\n",
    )?;
    let ac = run(
        &mut first,
        AnalysisKind::Ac,
        &["lin", "1", "10000", "10000"],
    )?;
    for (name, expected) in [
        (
            "v(a)",
            Complex::new(0.602_261_102_728_891, 0.029_988_806_345_131_71),
        ),
        (
            "v(b)",
            Complex::new(0.596_608_345_906_663_5, -0.044_983_209_517_697_58),
        ),
    ] {
        close(ac.value(name, 0).unwrap(), expected, 1e-10, 1e-12);
    }
    let mut relative = circuit(
        "relative references\nx1 a outer\nx2 b outer\n.subckt outer p\nxinner p inner\nf1 0 sense xinner::vdrive 1\nr1 sense 0 1\n.ends\n.subckt inner p\nvdrive p 0 ac 1 pn_rseries=2 pn_ccontrol=1u pn_control=1\nrload p 0 3\n.ends\n.end\n",
    )?;
    let ac = run(
        &mut relative,
        AnalysisKind::Ac,
        &["lin", "1", "10000", "10000"],
    )?;
    for name in ["v(a)", "v(b)"] {
        close(
            ac.value(name, 0).unwrap(),
            Complex::new(0.602_261_102_728_891, 0.029_988_806_345_131_71),
            1e-10,
            1e-12,
        );
    }
    Ok(())
}

/// The producer's `LTspice` reference includes a zero coupling coefficient:
/// the K card still selects the ideal-winding topology for both occurrences.
#[test]
fn winding_loss_and_bias_follow_resolved_coupling_membership() -> SpiceResult<()> {
    for (initialization, coupled, uncoupled) in [
        ("", 0., 0.000_199_980_001_999_800_03),
        (
            "ic=.1 pn_terminal_bias_op=0 pn_terminal_bias_tran=0 pn_terminal_bias_zero_series=1e-5 pn_exact_ic=1",
            0.999_900_009_999_000_3,
            1.,
        ),
    ] {
        let deck = format!(
            "conditional winding loss\nv1 supply 0 2\nr1 supply a 10\nr2 supply b 10\nr3 supply c 10\nx1 a cell\nx2 b cell\nx3 c cell\n.subckt cell p\nl1 p 0 3m pn_rseries_uncoupled=1m {initialization}\n.ends\nk1 x1::l1 x2::l1 0\n.end\n"
        );
        let mut circuit = circuit(&deck)?;
        let op = run(&mut circuit, AnalysisKind::OperatingPoint, &[])?;
        for (name, expected) in [("v(a)", coupled), ("v(b)", coupled), ("v(c)", uncoupled)] {
            close(
                op.value(name, 0).unwrap(),
                Complex::real(expected),
                1e-9,
                1e-12,
            );
        }
    }
    Ok(())
}

#[test]
fn conditional_network_alternatives_are_exclusive() {
    for (instance, diagnostic) in [
        (
            "v1 p 0 1 pn_ccontrol=1u pn_cparallel=1u",
            "pn_ccontrol conflicts",
        ),
        (
            "v1 p 0 1 pn_ccontrol=1u pn_cseries_shunt=1u",
            "pn_ccontrol conflicts",
        ),
        (
            "l1 p 0 1m pn_rseries=1 pn_rseries_uncoupled=1",
            "pn_rseries_uncoupled conflicts",
        ),
        (
            "l1 p 0 1m pn_terminal_bias_zero_series=1e-5",
            "pn_terminal_bias_zero_series requires",
        ),
    ] {
        let result = circuit(&format!("invalid alternative\n{instance}\n.end\n"));
        assert!(
            matches!(result, Err(error) if error.to_string().contains(diagnostic)),
            "{instance}"
        );
    }
}

#[test]
fn descendant_paths_require_actual_lexical_occurrences() {
    // A native root-level branch with a coincidentally matching flattened
    // name cannot satisfy an explicit path through a nonexistent X card.
    let result = circuit(
        "missing occurrence\nv.xmissing.vdrive out 0 1\nrload out 0 3\nb1 sense 0 v=i(xmissing::vdrive)\n.end\n",
    );
    assert!(
        matches!(result, Err(error) if error.to_string().contains("unresolved or ambiguous descendant device reference"))
    );
}

#[test]
fn late_coupling_membership_requires_atomic_reelaboration() -> SpiceResult<()> {
    use ngspice_rs::devices::{ModelContext, ModelResolver};
    let source = Parser::new().parse_deck(&parse_deck_text(
        Path::new("windings.cir"),
        "windings\nl1 a 0 1m pn_rseries_uncoupled=1m\nl2 b 0 1m pn_rseries_uncoupled=1m\n.end\n",
    ))?;
    let coupling = Parser::new().parse_deck(&parse_deck_text(
        Path::new("coupling.cir"),
        "late coupling\nk1 l1 l2 0\n.end\n",
    ))?;
    let mut existing = Circuit::from_netlist(&source)?;
    let count = existing.devices().len();
    let nodes = existing.nodes().len();
    let models = ModelResolver::new(&[])?;
    let result = existing.add_instances(&coupling.devices, &models, &ModelContext::default());
    assert!(matches!(result, Err(error) if error.to_string().contains("re-elaborate")));
    assert_eq!(existing.devices().len(), count);
    assert_eq!(existing.nodes().len(), nodes);
    Ok(())
}

#[test]
fn generated_conditional_network_members_cannot_be_replaced_independently() -> SpiceResult<()> {
    use ngspice_rs::devices::Resistor;
    use ngspice_rs::primitives::NodeId;

    let mut existing = circuit(
        "immutable physical network\nv1 out 0 ac 1 pn_rseries=2 pn_ccontrol=1u pn_control=1\nr1 out 0 3\n.end\n",
    )?;
    let out = existing.nodes().get("out").unwrap();
    let generated = existing
        .devices()
        .iter()
        .enumerate()
        .filter(|(_, device)| device.name() != "r1")
        .map(|(index, device)| (index, device.name().to_owned()))
        .collect::<Vec<_>>();
    assert!(generated.len() >= 3);
    for (index, name) in generated {
        let replacement = Resistor::new(&name, [out, NodeId::GROUND], 5.)?;
        let result = existing.replace_device(index, Box::new(replacement));
        assert!(matches!(result, Err(error) if error.to_string().contains("re-elaboration")));
        assert_eq!(existing.devices()[index].name(), name);
    }
    let ac = run(
        &mut existing,
        AnalysisKind::Ac,
        &["lin", "1", "10000", "10000"],
    )?;
    close(
        ac.value("v(out)", 0).unwrap(),
        Complex::new(0.596_608_345_906_663_5, -0.044_983_209_517_697_58),
        1e-10,
        1e-12,
    );
    Ok(())
}

#[test]
fn redundant_current_consumer_can_be_replaced_but_last_consumer_cannot() -> SpiceResult<()> {
    use ngspice_rs::devices::Resistor;
    use ngspice_rs::primitives::NodeId;

    let mut existing = circuit(
        "redundant references\nv1 out 0 ac 1 pn_rseries=2 pn_ccontrol=1u pn_control=1\nr1 out 0 3\nh1 sense1 0 v1 1\nh2 sense2 0 v1 1\n.end\n",
    )?;
    for (name, node, expected) in [("h1", "sense1", true), ("h2", "sense2", false)] {
        let index = existing
            .devices()
            .iter()
            .position(|device| device.name() == name)
            .unwrap();
        let sense = existing.nodes().get(node).unwrap();
        let replacement = Resistor::new(format!("r{node}"), [sense, NodeId::GROUND], 1.)?;
        let result = existing.replace_device(index, Box::new(replacement));
        if expected {
            result?;
        } else {
            assert!(matches!(result, Err(error) if error.to_string().contains("re-elaborate")));
            assert_eq!(existing.devices()[index].name(), name);
        }
    }
    let ac = run(
        &mut existing,
        AnalysisKind::Ac,
        &["lin", "1", "10000", "10000"],
    )?;
    close(
        ac.value("v(out)", 0).unwrap(),
        Complex::new(0.602_261_102_728_891, 0.029_988_806_345_131_71),
        1e-10,
        1e-12,
    );
    Ok(())
}

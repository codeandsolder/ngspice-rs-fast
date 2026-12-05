//! MOS model binning through the production parser, subcircuit expansion and
//! model resolver (#109). C bins only BSIM3/BSIM4/HiSIM2/HiSIM-HV models, none
//! of which this port simulates, so a selected bin is observed through the
//! explicit `NotYetPorted` error that names it; every C failure case is a
//! parse error. `tests/c_binning_reference.rs` checks the same selections
//! against the C binary.

use std::collections::BTreeSet;
use std::path::Path;

use ngspice_rs::analysis::RunConfig;
use ngspice_rs::devices::binning::{BinOptions, model_name_match};
use ngspice_rs::devices::{Circuit, ModelResolver};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::ast::{DeviceInstance, ModelCard, Netlist};
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::SpiceError;

const BINS: &str = "\
.model nch.1 nmos level=8 lmin=0.5u lmax=1u wmin=0.5u wmax=5u vth0=0.3
.model nch.2 nmos level=8 lmin=1u lmax=5u wmin=0.5u wmax=5u vth0=0.5
.model nch.3 nmos level=8 lmin=0.1u lmax=1u wmin=5u wmax=20u vth0=0.7
";

fn parse(body: &str) -> Netlist {
    let text = format!("binning\nvd d 0 1\nvg g 0 1\n{body}.op\n.end\n");
    Parser::new()
        .parse_deck(&parse_deck_text(Path::new("bins.cir"), &text))
        .unwrap()
}

fn elaborate(body: &str) -> SpiceError {
    let netlist = parse(body);
    let config = RunConfig::from_netlist(&netlist).unwrap();
    config
        .circuit(&netlist)
        .expect_err("this deck must be rejected during resolution")
}

/// The model card the resolver selects for a root-level instance.
fn selected_resolved(body: &str) -> String {
    let netlist = parse(body);
    let resolver = ModelResolver::new(&netlist.models).unwrap();
    let device = netlist.device("m1").unwrap();
    resolver
        .resolve(device)
        .unwrap()
        .unwrap()
        .card()
        .name
        .clone()
}

/// The model card the binned MOS instance selected, read from the device.
fn selected(body: &str) -> String {
    let netlist = parse(body);
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let circuit = config
        .circuit(&netlist)
        .unwrap_or_else(|error| panic!("{error}"));
    circuit
        .devices()
        .iter()
        .find_map(|device| device.model_name())
        .expect("the MOS device reports its model")
        .to_owned()
}

/// The model card of one named MOS device, after subcircuit expansion.
fn selected_named(body: &str, name: &str) -> String {
    let netlist = parse(body);
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let circuit = config
        .circuit(&netlist)
        .unwrap_or_else(|error| panic!("{error}"));
    circuit
        .device(name)
        .unwrap_or_else(|| {
            panic!(
                "no device {name}; have {:?}",
                circuit
                    .devices()
                    .iter()
                    .map(|device| device.name())
                    .collect::<Vec<_>>()
            )
        })
        .model_name()
        .unwrap_or_else(|| panic!("{name} reports no model"))
        .to_owned()
}

fn rejected(body: &str) -> String {
    let error = elaborate(body);
    assert!(matches!(error, SpiceError::Parse { .. }), "{error}");
    error.to_string()
}

#[test]
fn selects_by_length_and_width_with_inclusive_edges() {
    assert_eq!(
        selected(&format!("m1 d g 0 0 nch w=1u l=0.7u\n{BINS}")),
        "nch.1"
    );
    assert_eq!(
        selected(&format!("m1 d g 0 0 nch w=1u l=2u\n{BINS}")),
        "nch.2"
    );
    assert_eq!(
        selected(&format!("m1 d g 0 0 nch w=10u l=0.5u\n{BINS}")),
        "nch.3"
    );
    // L=1u is inside nch.1 (lmax) and nch.2 (lmin): the last declared wins.
    assert_eq!(
        selected(&format!("m1 d g 0 0 nch w=1u l=1u\n{BINS}")),
        "nch.2"
    );
    // W=5u, L=1u is inside all three; nch.3 is declared last.
    assert_eq!(
        selected(&format!("m1 d g 0 0 nch w=5u l=1u\n{BINS}")),
        "nch.3"
    );
    // A 0.9 nm excess is still on the edge, 1.1 nm is not.
    assert_eq!(
        selected(&format!("m1 d g 0 0 nch w=1u l=5.0009u\n{BINS}")),
        "nch.2"
    );
    assert!(
        rejected(&format!("m1 d g 0 0 nch w=1u l=5.0011u\n{BINS}"))
            .contains("no bin with all of lmin/lmax/wmin/wmax")
    );
}

#[test]
fn declaration_order_breaks_overlap_and_multiplier_is_ignored() {
    let reversed = "\
.model nch.2 nmos level=8 lmin=1u lmax=5u wmin=0.5u wmax=5u
.model nch.1 nmos level=8 lmin=0.5u lmax=1u wmin=0.5u wmax=5u
";
    assert_eq!(
        selected(&format!("m1 d g 0 0 nch w=1u l=1u\n{reversed}")),
        "nch.1"
    );
    assert_eq!(
        selected(&format!("m1 d g 0 0 nch w=1u l=0.7u m=8\n{BINS}")),
        "nch.1"
    );
    // Forward references bin like any other declaration.
    assert_eq!(
        selected(&format!("{BINS}m1 d g 0 0 NCH W=1U L=0.7U\n")),
        "nch.1"
    );
}

#[test]
fn exact_names_win_and_suffixes_must_be_digits() {
    let exact = "\
.model nch.1 nmos level=8 lmin=0.5u lmax=2u wmin=0.5u wmax=5u
.model nch nmos level=8
";
    // The exact name wins over every bin.
    assert_eq!(
        selected_resolved(&format!("m1 d g 0 0 nch w=1u l=1u\n{exact}")),
        "nch"
    );
    assert_eq!(
        selected(
            "m1 d g 0 0 nch w=1u l=1u\n.model nch.01 nmos level=49 lmin=0.5u lmax=2u wmin=0.5u wmax=5u\n"
        ),
        "nch.01"
    );
    let netlist = Parser::new().parse_deck(&parse_deck_text(
        Path::new("bins.cir"),
        "t\nm1 d g 0 0 nch w=1u l=1u\n.model nch.a nmos level=8 lmin=0.5u lmax=2u wmin=0.5u wmax=5u\n.end\n",
    ));
    let netlist = netlist.unwrap();
    assert!(matches!(
        Circuit::from_netlist(&netlist),
        Err(SpiceError::Parse { .. })
    ));
    assert!(model_name_match("nch", "nch.12").is_some());
}

#[test]
fn c_failure_cases_are_explicit_parse_errors() {
    let level1 = ".model nch.1 nmos level=1 lmin=0.5u lmax=2u wmin=0.5u wmax=5u\n";
    let message = rejected(&format!("m1 d g 0 0 nch w=1u l=1u\n{level1}"));
    assert!(message.contains("ngspice bins only BSIM3"), "{message}");
    assert!(message.contains("'nch.1' (bins.cir:5:1)"), "{message}");
    let message = rejected(&format!("m1 d g 0 0 nch l=1u\n{BINS}"));
    assert!(message.contains("needs both l and w"), "{message}");
    let message = rejected(&format!("m1 d g 0 0 nch w=1u l=10u\n{BINS}"));
    assert!(message.contains(" W=1e-6;"), "{message}");
    // A candidate without all four bounds is skipped.
    let partial = ".model nch.1 nmos level=8 lmin=0.5u lmax=2u wmin=0.5u\n";
    assert!(rejected(&format!("m1 d g 0 0 nch w=1u l=1u\n{partial}")).contains("no bin"));
}

#[test]
fn bjt_references_are_never_binned() {
    let netlist = Parser::new().parse_deck(&parse_deck_text(
        Path::new("bins.cir"),
        "t\nq1 c b 0 qn\n.model qn.1 npn\n.end\n",
    ));
    let netlist = netlist.unwrap();
    assert!(matches!(
        Circuit::from_netlist(&netlist),
        Err(SpiceError::Parse { .. })
    ));
}

#[test]
fn subcircuit_bins_shadow_outer_models_like_subckt_c() {
    let local = "\
x1 d g inv
.subckt inv a b
m1 a b 0 0 nch w=1u l=1u
.model nch.1 nmos level=8 lmin=0.5u lmax=2u wmin=0.5u wmax=20u
.model nch.2 nmos level=8 lmin=0.5u lmax=2u wmin=0.5u wmax=20u
.ends
";
    // Root instances keep every root bin in use while the local set wins for
    // the subcircuit body; the last declared local bin wins there.
    let roots = "m2 d g 0 0 nch w=1u l=0.7u\nm3 d g 0 0 nch w=1u l=2u\nm4 d g 0 0 nch w=5u l=1u\n";
    let body = format!("{local}{BINS}{roots}");
    assert_eq!(selected_named(&body, "m.x1.m1"), "x1:nch.2");
    assert_eq!(selected_named(&body, "m2"), "nch.1");
    assert_eq!(selected_named(&body, "m4"), "nch.3");
    // Root bins are used when the body declares none.
    let global = "\
x1 d g inv
.subckt inv a b
m1 a b 0 0 nch w=1u l=0.7u
.ends
";
    let body = format!("{global}{BINS}{roots}");
    assert_eq!(selected_named(&body, "m.x1.m1"), "nch.1");
    // A local bin set captures the name even when none of it fits and the
    // root has a fitting bin or an exact model (C: "could not find a valid
    // modelname").
    let narrow = "\
x1 d g inv
.subckt inv a b
m1 a b 0 0 nch w=10u l=1u
.model nch.1 nmos level=8 lmin=0.5u lmax=2u wmin=0.5u wmax=2u
.ends
";
    let message = rejected(&format!("{narrow}{BINS}"));
    assert!(message.contains("model 'x1:nch'"), "{message}");
    let message = rejected(&format!("{narrow}.model nch nmos level=1\n"));
    assert!(message.contains("'x1:nch.1'"), "{message}");
    // An exact local model still shadows root bins.
    let exact = "\
x1 d g inv
.subckt inv a b
m1 a b 0 0 nch w=1u l=1u
.model nch nmos level=8
.ends
";
    // The local exact model shadows the root bins; a root instance still uses
    // them, so nothing is an unused declaration.
    let both = format!("{exact}{BINS}m2 d g 0 0 nch w=1u l=0.7u\n");
    assert_eq!(selected_named(&both, "m.x1.m1"), "x1:nch");
    assert_eq!(selected_named(&both, "m2"), "nch.1");
}

#[test]
fn dormant_root_models_do_not_join_local_bins() {
    let local = "\
x1 d g inv
.subckt inv a b
m1 a b 0 0 nch w=1u l=1u
.model nch.1 nmos level=8 lmin=0.5u lmax=2u wmin=0.5u wmax=20u
.ends
";
    for separator in [".", ":"] {
        for suffix in ["", ".7"] {
            let root = format!(
                ".model x1{separator}nch{suffix} nmos level=8 lmin=0.5u lmax=2u wmin=0.5u wmax=20u\n"
            );
            for body in [format!("{local}{root}"), format!("{root}{local}")] {
                assert_eq!(selected_named(&body, "m.x1.m1"), "x1:nch.1");
            }
        }
    }
}

fn names<'a>(cards: impl Iterator<Item = &'a ModelCard>) -> Vec<String> {
    cards.map(|card| card.name.clone()).collect()
}

#[test]
fn resolver_exposes_candidates_and_selection() {
    let netlist = parse(&format!("m1 d g 0 0 nch w=2u l=2u\n{BINS}"));
    let resolver = ModelResolver::new(&netlist.models).unwrap();

    assert_eq!(
        names(resolver.bin_candidates("NCH")),
        ["nch.1", "nch.2", "nch.3"]
    );
    assert_eq!(
        names(resolver.declarations_for("nch")),
        ["nch.1", "nch.2", "nch.3"]
    );
    assert_eq!(names(resolver.declarations_for("nch.2")), ["nch.2"]);
    let mos = netlist
        .devices
        .iter()
        .find(|d| d.designator == 'm')
        .unwrap();
    assert_eq!(resolver.select_bin(mos).unwrap().unwrap().name, "nch.2");
    // The resolver API and deck option must select the same scaled bin.
    let scaled = ModelResolver::new(&netlist.models)
        .unwrap()
        .with_bin_options(BinOptions {
            scale: 0.35,
            wnflag: false,
        });
    assert_eq!(scaled.select_bin(mos).unwrap().unwrap().name, "nch.1");
    let scaled_deck = parse(&format!(
        "{BINS}m1 d g 0 0 nch l=2u w=2u\n.options scale=0.35\n"
    ));
    let config = RunConfig::from_netlist(&scaled_deck).unwrap();
    let circuit = config.circuit(&scaled_deck).unwrap();
    assert_eq!(circuit.device("m1").unwrap().model_name(), Some("nch.1"));

    // An exact-name or non-MOS reference is not a binning lookup.
    let vd = netlist.devices.iter().find(|d| d.name == "vd").unwrap();
    assert!(resolver.select_bin(vd).unwrap().is_none());
    assert!(Circuit::from_netlist(&netlist).is_ok());
}

#[test]
fn indexed_declarations_match_scan_for_dotted_and_case_insensitive_names() {
    let example = parse(BINS);
    let mut cards = Vec::new();
    for name in [
        "Nch.2",
        "nch.01",
        "NCH.2",
        "nch.",
        "nch.a",
        "nch.1a",
        "nch.2.0",
        "nch.2.1",
        "nch.2.01",
        "nch.2.0",
        "nch",
        "nch.１２",
        "µ.1",
        "µ.2",
        "Μ.1",
        "unrelated.42",
    ] {
        let mut card = example.models[0].clone();
        card.name = name.into();
        cards.push(card);
    }
    let resolver = ModelResolver::new(&cards).unwrap();
    let mut seen = BTreeSet::new();
    let first: Vec<_> = cards
        .iter()
        .filter(|card| seen.insert(card.name.to_ascii_lowercase()))
        .collect();
    for query in [
        "nch", "NCH", "nch.2", "NCH.2", "nch.01", "µ", "Μ", "missing", "nch.",
    ] {
        let mut exact = None;
        let mut candidates = Vec::new();
        for &card in &first {
            match model_name_match(query, &card.name) {
                Some(ngspice_rs::devices::binning::NameMatch::Exact) => exact = Some(card),
                Some(ngspice_rs::devices::binning::NameMatch::Bin) => candidates.push(card),
                None => {}
            }
        }
        assert_eq!(resolver.model(query), exact);
        assert_eq!(
            resolver.bin_candidates(query).collect::<Vec<_>>(),
            candidates
        );
        let expected: Vec<_> = exact.map_or(candidates, |card| vec![card]);
        assert_eq!(
            resolver.declarations_for(query).collect::<Vec<_>>(),
            expected
        );
    }
}

fn setter_value(device: &mut DeviceInstance, name: &str, value: &str) {
    device
        .parameters
        .iter_mut()
        .find(|p| p.name == name)
        .unwrap()
        .value = value.into();
}

fn corrupt_bound(card: &mut ModelCard) {
    card.parameters
        .iter_mut()
        .find(|p| p.name == "lmin")
        .unwrap()
        .value = "broken".into();
}

#[test]
fn lazy_bound_validation_respects_precedence_and_geometry_changes() {
    let mut deck = parse(&format!(
        "m1 d g 0 0 nch w=1u l=1u
{BINS}"
    ));
    let mut malformed = deck.models[0].clone();
    malformed.name = "nch.0".into();
    corrupt_bound(&mut malformed);
    let mut shadowed = deck.models[1].clone();
    shadowed.name = "NCH.2".into();
    corrupt_bound(&mut shadowed);
    deck.models.insert(0, malformed);
    deck.models.push(shadowed);

    let resolver = ModelResolver::new(&deck.models).unwrap();
    let mut device = deck.device("m1").unwrap().clone();
    device.model = Some("NCH".into());
    for length in ["1u", "2u", "0.7u", "10u", "2u", "10u", "1u"] {
        setter_value(&mut device, "l", length);
        let result = resolver.resolve(&device);
        match length {
            "0.7u" => assert_eq!(result.unwrap().unwrap().card().name, "nch.1"),
            "10u" => {
                let error = result.unwrap_err();
                let SpiceError::Parse { location, .. } = error else {
                    panic!("expected malformed bound: {error}");
                };
                assert_eq!(
                    location,
                    deck.models[0]
                        .parameters
                        .iter()
                        .find(|p| p.name == "lmin")
                        .unwrap()
                        .location
                );
            }
            _ => assert_eq!(result.unwrap().unwrap().card().name, "nch.2"),
        }
    }
    // Exact lookup bypasses geometry and bounds, even after the bound failure
    // has been cached; wrong-family diagnostics precede level validation.
    device.model = Some("nch.0".into());
    setter_value(&mut device, "l", "broken");
    assert_eq!(
        resolver.resolve(&device).unwrap().unwrap().card().name,
        "nch.0"
    );
    device.designator = 'q';
    assert!(
        resolver
            .resolve(&device)
            .unwrap_err()
            .to_string()
            .contains("wrong model family")
    );
}

#[test]
fn selector_failures_remain_declaration_local_and_follow_family_check() {
    let mut deck = parse(&format!(
        "m1 d g 0 0 nch w=1u l=1u
{BINS}"
    ));
    // Make nch.2's ordered level setter disagree with the raw first-level
    // cache. Selection of the bin remains valid; only resolution diagnoses it.
    deck.models[1].level = Some(49.);
    let resolver = ModelResolver::new(&deck.models).unwrap();
    let mut device = deck.device("m1").unwrap().clone();
    assert_eq!(resolver.select_bin(&device).unwrap().unwrap().name, "nch.2");
    let error = resolver.resolve(&device).unwrap_err();
    assert!(error.to_string().contains("raw level cache"));
    device.model = Some("NCH.2".into());
    device.designator = 'q';
    assert!(
        resolver
            .resolve(&device)
            .unwrap_err()
            .to_string()
            .contains("wrong model family")
    );
    device.designator = 'm';
    assert_eq!(resolver.resolve(&device).unwrap_err(), error);
    device.model = Some("nch.1".into());
    assert_eq!(
        resolver.resolve(&device).unwrap().unwrap().card().name,
        "nch.1"
    );
}

#[test]
fn scoped_bin_groups_emit_once_in_declaration_order_for_each_instance() {
    use ngspice_rs::devices::subckt::{SubcircuitLimits, expand_subcircuits};
    use ngspice_rs::netlist::eval::ParamScope;
    use std::sync::Arc;

    let deck = parse(
        "\
x1 d g inv
x2 d g inv
.subckt inv a b
m1 a b 0 0 nch w=1u l=1u
m2 a b 0 0 nch w=1u l=1u
.model nch.10 nmos level=8 lmin=0.5u lmax=2u wmin=0.5u wmax=2u
.model nch.2 nmos level=8 lmin=0.5u lmax=2u wmin=0.5u wmax=2u
.model NCH.10 nmos level=8 lmin=10u lmax=20u wmin=10u wmax=20u
.ends
",
    );
    let scope = Arc::new(ParamScope::root(&deck.params).unwrap());
    let expanded = expand_subcircuits(&deck, &scope, SubcircuitLimits::default()).unwrap();
    assert_eq!(
        names(expanded.models.iter()),
        [
            "x1:nch.10",
            "x1:nch.2",
            "x1:nch.10",
            "x2:nch.10",
            "x2:nch.2",
            "x2:nch.10"
        ]
    );
    let resolver = ModelResolver::new(&expanded.models).unwrap();
    for instance in expanded.devices.iter().filter(|d| d.designator == 'm') {
        let selected = resolver.resolve(instance).unwrap().unwrap();
        assert_eq!(
            selected.card().name,
            format!("{}.2", instance.model.as_deref().unwrap())
        );
    }
}

fn sweep_deck(length: f64, width: f64, scale: f64, temperature: f64) -> Netlist {
    parse(&format!(
        "m1 d g 0 0 nch l={length:.17e} w={width:.17e} m=2 nrd=2 nrs=3\n\
         .model nch.1 nmos level=8 lmin=0.5u lmax=1.1u wmin=0.5u wmax=5u vth0=0.3\n\
         .model nch.2 nmos level=8 lmin=1u lmax=3u wmin=0.5u wmax=5u vth0=0.5 rsh=10\n\
         .options scale={scale} temp={temperature} reltol=1e-10 vntol=1e-12\n"
    ))
}

fn operating(netlist: &Netlist) -> ngspice_rs::analysis::Plot {
    let config = RunConfig::from_netlist(netlist).unwrap();
    let mut circuit = config.circuit(netlist).unwrap();
    config
        .plan_for(&netlist.analyses[0])
        .unwrap()
        .run(&mut circuit, &config.context())
        .unwrap()
}

#[test]
fn geometry_sweep_rebinds_overlapping_bins_and_structural_nodes() {
    use ngspice_rs::analysis::AnalysisInput;
    use ngspice_rs::primitives::AnalysisKind;
    let scale = 0.5;
    let width = 4e-6;
    let netlist = sweep_deck(1.5e-6, width, scale, 27.);
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut circuit = config.circuit(&netlist).unwrap();
    let context = config.context();
    let op = config.plan_for(&netlist.analyses[0]).unwrap();
    let before = op.run(&mut circuit, &context).unwrap();
    let plan = AnalysisInput::with_arguments(
        AnalysisKind::DcSweep,
        "@M1[L] 1.5u 5u 0.5u temp 27 67 40 rtol=1e-10 vntol=1e-12".split_whitespace(),
    )
    .resolve()
    .unwrap();
    let plot = plan.run(&mut circuit, &context).unwrap();
    assert_eq!(plot.point_count(), 16);
    // ngspice 47, independent .op deck for each written geometry and
    // temperature (not the upstream sweep, which retains the initial bin).
    let reference = [
        -1.943_144_339_543_338e-5,
        -3.307_775_240_504_74e-6,
        -3.413_497_936_075_038e-6,
        -3.375_858_672_369_225e-6,
        -3.262_494_419_578_599e-6,
        -3.115_833_245_859_179e-6,
        -2.959_168_509_439_336e-6,
        -2.804_334_553_851_984e-6,
        -1.694_539_439_993_244e-5,
        -3.054_924_100_714_951e-6,
        -3.106_272_316_172_332e-6,
        -3.044_485_047_329_348e-6,
        -2.925_138_229_664_67e-6,
        -2.782_490_373_373_636e-6,
        -2.634_984_731_075_818e-6,
        -2.491_724_822_986_652e-6,
    ];
    for (row, &want) in reference.iter().enumerate() {
        let current = plot.value("i(vd)", row).unwrap().re;
        assert!(
            (current - want).abs() <= 1e-3f64.mul_add(want.abs(), 1e-12),
            "independent ngspice row {row}: {current:e} vs {want:e}"
        );
        let drain = plot.value("v(m1#drain)", row).unwrap().re;
        let source = plot.value("v(m1#source)", row).unwrap().re;
        if row % 8 == 0 {
            assert!(drain.is_nan() && source.is_nan());
        } else {
            assert!(drain.is_finite() && source.is_finite());
        }
    }
    for row in 0..plot.point_count() {
        let length = plot.value("v(param-sweep)", row).unwrap().re;
        let temperature = if row < 8 { 27. } else { 67. };
        let expected = operating(&sweep_deck(length, width, scale, temperature));
        let current = plot.value("i(vd)", row).unwrap().re;
        let want = expected.value("i(vd)", 0).unwrap().re;
        assert!(
            (current - want).abs() <= 1e-6f64.mul_add(want.abs(), 1e-10),
            "row {row}: {current:e} vs {want:e}"
        );
        for variable in expected.variables() {
            let actual = plot.value(&variable.name, row).unwrap();
            let want = expected.value(&variable.name, 0).unwrap();
            assert!(
                (actual.re - want.re).abs() <= 1e-6f64.mul_add(want.re.abs(), 1e-9),
                "row {row}: {}: {actual:?} vs {want:?}",
                variable.name
            );
        }
    }
    let after = op.run(&mut circuit, &context).unwrap();
    assert_eq!(before, after);
    assert_eq!(circuit.device("m1").unwrap().model_name(), Some("nch.1"));
    let absent = AnalysisInput::with_arguments(
        AnalysisKind::DcSweep,
        "@m1[l] 1.5u 8u 0.5u".split_whitespace(),
    )
    .resolve()
    .unwrap();
    assert!(absent.run(&mut circuit, &context).is_err());
    assert_eq!(before, op.run(&mut circuit, &context).unwrap());
}

#[test]
fn retained_bin_expressions_are_validated_without_instantiating_dormant_models() {
    let body = "m1 d g 0 0 nch w=1u l=1u\n.model nch nmos level=8\n.model nch.1 nmos level=8 lmin={missing}\n";
    assert!(elaborate(body).to_string().contains("missing"));
    let unrelated = body.replace("nch.1", "dormant.1");
    assert_eq!(selected(&unrelated), "nch");
    let local_exact = format!(
        "x1 d g inv\n.subckt inv a b\n{}\n.ends\n",
        body.replace("m1 d g", "m1 a b")
    );
    assert!(elaborate(&local_exact).to_string().contains("missing"));
    let unselected = "m1 d g 0 0 nch w=1u l=1u\n.model nch.1 nmos level=8 lmin=.5u lmax=1.5u wmin=.5u wmax=2u\n.model nch.2 nmos level=8 lmin=1.5u lmax=3u wmin=.5u wmax=2u vth0={missing}\n";
    assert!(elaborate(unselected).to_string().contains("missing"));
    let local = "x1 d g inv\n.subckt inv a b\nm1 a b 0 0 nch w=1u l=1u\n.model nch.1 nmos level=8 lmin=0.5u lmax=2u wmin=0.5u wmax=2u\n.ends\n.model nch nmos level=1 vto={missing}\n";
    assert_eq!(selected_named(local, "m.x1.m1"), "x1:nch.1");
}

#[test]
fn geometry_sweep_rechecks_an_earlier_physical_candidate() {
    use ngspice_rs::analysis::AnalysisInput;
    use ngspice_rs::primitives::AnalysisKind;
    let netlist = parse(
        "x1 d g cell\n.subckt cell d g\n\
         .model nm.1 nmos level=8 lmin=.5u lmax=2u wmin=.5u wmax=2u\n\
         m1 d g 0 0 nm w=1u l=1u\n.ends\n\
         .model alt nmos level=8 vth0=.7\n\
         vbulk x1:nm 0 0\nmroot d g 0 x1:nm alt w=3u l=1u\n",
    );
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let mut circuit = config.circuit(&netlist).unwrap();
    assert_eq!(circuit.device("mroot").unwrap().model_name(), Some("alt"));
    let context = config.context();
    let plan = AnalysisInput::with_arguments(
        AnalysisKind::DcSweep,
        "@mroot[w] 3u 1u -1u".split_whitespace(),
    )
    .resolve()
    .unwrap();
    // At 2u the earlier bin fits. C selects it, then rejects the
    // three-terminal MOS layout instead of falling back to ALT.
    let error = plan.run(&mut circuit, &context).unwrap_err();
    assert!(error.to_string().contains("four terminals"), "{error}");
    assert_eq!(circuit.device("mroot").unwrap().model_name(), Some("alt"));
}

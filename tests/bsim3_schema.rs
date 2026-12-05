//! BSIM3 B3-0 input plumbing, not a simulation or default/setup claim.

use ngspice_conformance::arithmetic as oracle_math;

use std::collections::BTreeSet;
use std::path::Path;

use ngspice_rs::devices::bsim3::{self, Access, Inputs, ModelParameters, Value, parameters};
use ngspice_rs::devices::{Circuit, ModelContext, ModelResolver};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::ast::{Netlist, ParameterKind};
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::SpiceResult;

#[path = "support/model_schema_contract.rs"]
mod model_schema_contract;

use model_schema_contract::SchemaContract;

fn contract_model_inputs(assignment: &str) -> SpiceResult<Inputs> {
    inputs(assignment, "").map(|(model, _)| model.inputs)
}

fn contract_instance_inputs(assignment: &str) -> SpiceResult<Inputs> {
    inputs("", assignment).map(|(_, instance)| instance)
}

fn contract_prepare_instance(
    model: &ngspice_rs::devices::ResolvedModel<'_>,
    device: &ngspice_rs::netlist::ast::DeviceInstance,
) -> SpiceResult<Inputs> {
    bsim3::model_parameters(model)?.instance_parameters(device, 1.)
}

fn contract() -> SchemaContract {
    SchemaContract {
        family: "BSIM3",
        level: 8,
        model_version: "3.3.0",
        model_table: parameters::MODEL,
        instance_table: parameters::INSTANCE,
        access_cases: &[
            ("l", Access::ReadWrite),
            ("w", Access::ReadWrite),
            ("off", Access::ReadWrite),
            ("ic", Access::Input),
            ("gm", Access::Output),
            ("vth", Access::Output),
            ("id", Access::Output),
        ],
        model_inputs: contract_model_inputs,
        instance_inputs: contract_instance_inputs,
        instantiate: contract_prepare_instance,
    }
}

fn deck(body: &str) -> Netlist {
    Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("bsim3.cir"),
            &format!("BSIM3 inputs\n{body}\n.end\n"),
        ))
        .unwrap()
}
fn inputs(model: &str, instance: &str) -> SpiceResult<(ModelParameters, Inputs)> {
    let netlist = deck(&format!(
        "m1 drain gate source bulk nn {instance}\n.model nn nmos level=8 {model}"
    ));
    let resolver = ModelResolver::new(&netlist.models)?;
    let model_binding = resolver.resolve(&netlist.devices[0])?.unwrap();
    let model = bsim3::model_parameters(&model_binding)?;
    let instance = model.instance_parameters(&netlist.devices[0], 1.)?;
    Ok((model, instance))
}
fn real(inputs: &Inputs, name: &str) -> f64 {
    match &inputs
        .get(name)
        .unwrap_or_else(|| panic!("missing {name}"))
        .value
    {
        Value::Real(value) => *value,
        value => panic!("{name} is not real: {value:?}"),
    }
}
fn close(a: f64, b: f64) {
    assert!(
        (a - b).abs() <= oracle_math::product_add(b.abs(), 1e-14, 1e-30),
        "{a:e} != {b:e}"
    );
}

#[test]
fn generated_tables_preserve_every_entry_alias_and_setter_field() {
    assert_eq!(parameters::MODEL.len(), 429);
    assert_eq!(parameters::INSTANCE.len(), 49);
    assert_eq!(
        parameters::INSTANCE
            .iter()
            .filter(|p| p.access != Access::Output)
            .count(),
        19
    );
    assert_eq!(
        parameters::MODEL
            .iter()
            .filter(|p| p.redundant)
            .map(|p| p.name)
            .collect::<Vec<_>>(),
        ["vtho", "lvtho", "wvtho", "pvtho"]
    );
    assert_eq!(
        parameters::MODEL
            .iter()
            .map(|p| p.id)
            .collect::<BTreeSet<_>>()
            .len(),
        425
    );
    assert_eq!(parameters::MODEL[0].name, "capmod");
    assert_eq!(parameters::MODEL.last().unwrap().name, "pmos");
    contract().assert_generated_tables();
    contract().assert_independent_access_expectations();
    let nch = parameters::MODEL.iter().find(|p| p.name == "nch").unwrap();
    assert_eq!(nch.c_field, Some("BSIM3npeak"));
    assert_eq!(nch.c_given, Some("BSIM3npeakGiven"));
    let off = parameters::INSTANCE
        .iter()
        .find(|p| p.name == "off")
        .unwrap();
    assert_eq!(off.c_field, Some("BSIM3off"));
    assert_eq!(off.c_given, None);
    assert_eq!(
        parameters::SOURCE_REVISION,
        "fa6c2a236507fd440c671de237cad4f49a4e6b68"
    );
}

#[test]
fn every_model_keyword_is_an_actual_typed_setter() {
    contract().assert_model_setters();
}

#[test]
fn instance_keywords_keep_types_and_ask_only_rows_are_not_setters() {
    contract().assert_instance_setters_and_asks();
}

#[test]
fn aliases_flags_order_and_source_locations_survive_validation() {
    let netlist =
        deck("m1 d g s b nn\n.model nn nmos level=49 vth0=0.3 VTHO=0.4 vth0=0.5 pmos nmos pmos");
    let before = netlist.clone();
    let resolver = ModelResolver::new(&netlist.models).unwrap();
    let model =
        bsim3::model_parameters(&resolver.resolve(&netlist.devices[0]).unwrap().unwrap()).unwrap();
    assert_eq!(model.polarity, -1);
    assert_eq!(real(&model.inputs, "vth0"), 0.5);
    assert_eq!(real(&model.inputs, "VTHO"), 0.5);
    assert_eq!(
        model
            .inputs
            .applied()
            .iter()
            .map(|p| p.parameter.name)
            .collect::<Vec<_>>(),
        ["vth0", "vtho", "vth0", "pmos", "nmos", "pmos"]
    );
    assert_eq!(
        model.inputs.applied()[1].location,
        netlist.models[0].parameters[2].location
    );
    assert_eq!(netlist, before);
}

#[test]
fn input_projection_does_not_invent_setup_defaults_or_units() {
    let (model, instance) = inputs("", "").unwrap();
    assert_eq!(model.polarity, 1);
    assert_eq!(model.inputs.applied(), []);
    assert_eq!(instance.applied(), []);
    for name in ["tox", "tnom", "capmod", "u0"] {
        assert!(model.inputs.get(name).is_none());
    }
    let u0 = parameters::MODEL.iter().find(|p| p.name == "u0").unwrap();
    assert_eq!(
        u0.input_unit(),
        None,
        "mobility units depend on setup conventions"
    );
}

#[test]
fn setter_conversions_follow_c_thresholds_and_integer_rounding() {
    let (model, instance) = inputs(
        "tnom=50 nch=1e21 ngate=1.000002e24 lnch=1e21 lngate=1.1e23 capmod=2.5 nqsmod=-1.5",
        "geo=-1.6",
    )
    .unwrap();
    close(real(&model.inputs, "tnom"), 323.15);
    close(real(&model.inputs, "nch"), 1e15);
    close(real(&model.inputs, "ngate"), 1.000_002e18);
    close(real(&model.inputs, "lnch"), 1e15);
    close(real(&model.inputs, "lngate"), 1.1e17);
    assert_eq!(model.inputs.get("capmod").unwrap().value, Value::Integer(3));
    assert_eq!(
        model.inputs.get("nqsmod").unwrap().value,
        Value::Integer(-1)
    );
    assert_eq!(instance.get("geo").unwrap().value, Value::Integer(-2));
    // C IF_INTEGER accepts the asymmetric signed minimum; all integer
    // setters use the same checked conversion and reject either overflow.
    for (number, expected) in [("-2147483648", i32::MIN), ("2147483647", i32::MAX)] {
        let (edge, _) = inputs(&format!("nqsmod={number}"), "").unwrap();
        assert_eq!(
            edge.inputs.get("nqsmod").unwrap().value,
            Value::Integer(expected),
            "nqsmod={number}"
        );
    }
    for outside in ["-2147483649", "2147483648"] {
        assert!(inputs(&format!("nqsmod={outside}"), "").is_err());
    }
    // Keep textual literals clear of the branch boundary: INPevaluate uses
    // platform pow(10, exponent), so the spelling 1e23 can be one ulp above
    // the C binary64 threshold on GNU/Linux. Exact setter boundaries are
    // tested separately with binary64 inputs in bsim3::tests.
    let (below, _) = inputs("nch=0.99e20 ngate=1e24 lngate=0.99e23 nsub=1e21", "").unwrap();
    close(real(&below.inputs, "nch"), 0.99e20);
    close(real(&below.inputs, "ngate"), 1e24);
    close(real(&below.inputs, "lngate"), 0.99e23);
    close(real(&below.inputs, "nsub"), 1e21); // NSUB has no setter conversion.
    for assignment in [
        "nqsmod=2147483648",
        "nqsmod=-2147483649",
        "tnom=-273.15",
        "bogus=1",
        "nfactor={missing}",
    ] {
        assert!(inputs(assignment, "").is_err(), "{assignment}");
    }
}

#[test]
fn model_instance_defaults_and_ic_keep_c_precedence_and_scaling_order() {
    let (model, instance) = inputs(
        "l=1u l=2u w=4u m=7",
        "w=5u m=2 ic=(0.1 0.2 -0.3) icvgs=0.4 off",
    )
    .unwrap();
    close(real(&instance, "l"), 1e-6); // create_model prepends: first default wins.
    close(real(&instance, "w"), 5e-6);
    close(real(&instance, "m"), 2.);
    close(real(&instance, "icvgs"), 0.4);
    assert_eq!(instance.get("off").unwrap().value, Value::Flag(true));
    let netlist = deck("m1 d g s b nn ad=1e-200 as=0 pd=1e-200\n.model nn nmos level=8");
    let resolver = ModelResolver::new(&netlist.models).unwrap();
    let plain =
        bsim3::model_parameters(&resolver.resolve(&netlist.devices[0]).unwrap().unwrap()).unwrap();
    let scaled = plain
        .instance_parameters(&netlist.devices[0], 1e200)
        .unwrap();
    close(real(&scaled, "ad"), 1e200); // (area * scale) * scale, not area * scale^2.
    assert_eq!(real(&scaled, "as"), 0.);
    assert_eq!(real(&scaled, "pd"), 1.);
    for scale in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(
            model
                .instance_parameters(&netlist.devices[0], scale)
                .is_err()
        );
    }
    let (_, no_m) = inputs("m=7", "").unwrap();
    assert!(
        no_m.get("m").is_none(),
        "model multiplier is discarded, not a default"
    );
}

#[test]
fn version_selection_is_textual_first_wins_and_round_trips() {
    for level in [8, 49] {
        for version in ["3.3", "3.30", "3.3.0", "3.3.1"] {
            let netlist = deck(&format!(
                "m1 d g s b nn\n.model nn nmos level={level} version={version} version=3.2.4"
            ));
            let resolver = ModelResolver::new(&netlist.models).unwrap();
            let model_binding = resolver.resolve(&netlist.devices[0]).unwrap().unwrap();
            assert_eq!(
                bsim3::select_version(model_binding.card()).unwrap(),
                version
            );
            let model = bsim3::model_parameters(&model_binding).unwrap();
            assert_eq!(
                model.inputs.get("version").unwrap().value,
                Value::String("3.2.4".into())
            );
            let written = ngspice_rs::netlist::writer::write_netlist(&netlist).unwrap();
            let reparsed = Parser::new()
                .parse_deck(&parse_deck_text(Path::new("written.cir"), &written))
                .unwrap();
            assert_eq!(
                reparsed.models[0]
                    .parameters
                    .iter()
                    .map(|p| (&p.name, &p.value, &p.kind))
                    .collect::<Vec<_>>(),
                netlist.models[0]
                    .parameters
                    .iter()
                    .map(|p| (&p.name, &p.value, &p.kind))
                    .collect::<Vec<_>>()
            );
        }
    }
    let (old, instance) = inputs(
        "version=3.0 version=3.3.0",
        "l=1u ic=(0.2,0.6,-0.1) ic=(0.3)",
    )
    .unwrap();
    assert!(old.inputs.get("version").is_none());
    assert_eq!(
        instance.initial_conditions(),
        [Some(0.3), Some(0.6), Some(-0.1)]
    );
    let error = inputs("version=3.1 version=3.3.0", "").unwrap_err();
    assert!(error.is_not_yet_ported(), "{error}");
    assert!(error.to_string().contains("bsim3v1/"), "{error}");
    let dotted = deck(".model nn nmos level=8 version=3.3.0");
    assert_eq!(dotted.models[0].parameters[1].kind, ParameterKind::Textual);
    for value in ["", "\"3.3.0\"", "{v}", "'3.3.0'"] {
        let result = Parser::new().parse_deck(&parse_deck_text(
            Path::new("bad-version.cir"),
            &format!("bad\n.model nn nmos level=8 version={value}\n.end\n"),
        ));
        assert!(result.is_err(), "version={value}");
    }
}

#[test]
fn pdk_shaped_cards_reach_the_schema_after_real_bin_selection() {
    let text = include_str!("../conformance/parser/bsim3_schema.cir");
    let netlist = Parser::new()
        .parse_deck(&parse_deck_text(Path::new("bsim3_schema.cir"), text))
        .unwrap();
    let resolver = ModelResolver::new(&netlist.models).unwrap();
    for (name, selected, polarity) in [("m1", "nch.1", 1), ("m2", "pcore", -1)] {
        let instance = netlist.device(name).unwrap();
        let model_binding = resolver.resolve(instance).unwrap().unwrap();
        assert_eq!(model_binding.card().name, selected);
        let model = bsim3::model_parameters(&model_binding).unwrap();
        assert_eq!(model.polarity, polarity);
        let values = model.instance_parameters(instance, 1.).unwrap();
        assert!(values.get("l").is_some());
        close(real(&model.inputs, "tox"), 4.1e-9);
    }
    let written = ngspice_rs::netlist::writer::write_netlist(&netlist).unwrap();
    let reparsed = Parser::new()
        .parse_deck(&parse_deck_text(Path::new("copy.cir"), &written))
        .unwrap();
    assert_eq!(
        ngspice_rs::netlist::writer::write_netlist(&reparsed).unwrap(),
        written
    );
    // Both binned PDK-shaped instances build a DC device (RSH creates the
    // internal primes) instead of failing the factory.
    let circuit = Circuit::from_netlist(&netlist).unwrap();
    assert_eq!(circuit.devices().len(), netlist.devices.len());
}

#[test]
fn validated_levels_build_a_real_device_with_charge_state() {
    for level in [8, 49] {
        let netlist = deck(&format!(
            "m1 newd newg news newb nn l=1u w=2u\n.model nn nmos level={level} version=3.3.0 tox=4n"
        ));
        let resolver = ModelResolver::new(&netlist.models).unwrap();
        let mut circuit = Circuit::new();
        circuit
            .add_instance(&netlist.devices[0], &resolver, &ModelContext::default())
            .unwrap();
        assert_eq!(circuit.devices().len(), 1);
        // Ground plus the four external nodes.
        assert_eq!(circuit.nodes().len(), 5);
        // The DC state block plus C's `capMod=3` charge slots.
        assert_eq!(circuit.devices()[0].state_count(), 28);
        // Unknowns are assigned when the circuit is finalized.
        assert_eq!(circuit.devices()[0].terminals().len(), 4);
    }
}

#[test]
fn native_v32_schema_and_exact_release_selection() {
    use bsim3::parameters_v32 as v32;
    use model_compact_intrinsic::{Bsim3Revision, bsim3v32::Revision};
    assert_eq!(v32::MODEL.len(), 428);
    assert_eq!(v32::INSTANCE.len(), 45);
    assert_eq!(v32::SOURCE_REVISION, parameters::SOURCE_REVISION);
    for (first, last, expected) in [
        ("3.2.4", "3.2", Bsim3Revision::V32(Revision::V320)),
        ("3.2", "3.2.2", Bsim3Revision::V32(Revision::V322)),
        ("3.2", "3.23", Bsim3Revision::V32(Revision::V323)),
        ("3.2", "3.24suffix", Bsim3Revision::V32(Revision::V324)),
        ("3.2.4.0", "3.2.4.0", Bsim3Revision::V32(Revision::V320)),
        ("3.24default", "3.2.4", Bsim3Revision::V33),
        ("3.0default", "3.3.0", Bsim3Revision::V33),
    ] {
        let (model, _) = inputs(&format!("version={first} version={last}"), "").unwrap();
        assert_eq!(
            model
                .model_defaults(&ModelContext::default())
                .unwrap()
                .revision(),
            expected
        );
    }
    let (model, instance) =
        inputs("version=3.2.4 lmlt=1.2", "ic=(0.1,0.2,-0.3) ic=(0.4) nrd=0").unwrap();
    close(real(&model.inputs, "lmlt"), 1.2);
    assert_eq!(
        instance
            .initial_conditions()
            .map(|value| value.map(f64::to_bits)),
        [
            Some(0.4_f64.to_bits()),
            Some(0.2_f64.to_bits()),
            Some((-0.3_f64).to_bits())
        ]
    );
    assert!(instance.get("nrs").is_none());
    close(real(&instance, "nrd"), 0.);
    for invalid in ["acnqsmod=1", "lintnoi=1n"] {
        assert!(
            inputs(&format!("version=3.2.4 {invalid}"), "").is_err(),
            "{invalid}"
        );
    }
    assert!(inputs("version=3.3.0 lmlt=1.2", "").is_err());
    assert!(inputs("version=3.2.4", "icvds=0.1").is_err());
}

#[test]
fn native_release_setters_match_the_producer_schema() {
    use bsim3::{InputType, parameters_v0 as v0, parameters_v32 as v32};
    use model_compact_intrinsic::{ModelVariant, ParameterScope};
    for (version, variant, model_table, instance_table) in [
        ("3.0", ModelVariant::Bsim3V0, v0::MODEL, v0::INSTANCE),
        ("3.2.4", ModelVariant::Bsim3V32, v32::MODEL, v32::INSTANCE),
    ] {
        for parameter in model_table {
            let assignment = match parameter.input_type {
                InputType::Real => format!("{}=0.25", parameter.name),
                InputType::Integer => format!("{}=1", parameter.name),
                InputType::Flag => parameter.name.to_owned(),
                InputType::String => format!("version={version}"),
                InputType::RealVector => panic!("unexpected model vector"),
            };
            let (model, _) = inputs(&format!("version={version} {assignment}"), "")
                .unwrap_or_else(|error| panic!("{}: {error}", parameter.name));
            assert!(model.inputs.get(parameter.name).is_some());
            assert!(
                variant
                    .parameter(ParameterScope::Model, parameter.name)
                    .is_some()
            );
        }
        for parameter in instance_table {
            if parameter.access == Access::Output {
                let netlist = deck(&format!(
                    "m1 d g s b nn\n.model nn nmos level=8 version={version}"
                ));
                let resolver = ModelResolver::new(&netlist.models).unwrap();
                let model_binding = resolver.resolve(&netlist.devices[0]).unwrap().unwrap();
                let model = bsim3::model_parameters(&model_binding).unwrap();
                let mut instance = netlist.devices[0].clone();
                instance
                    .parameters
                    .push(ngspice_rs::netlist::ast::ParameterAssignment {
                        name: parameter.name.into(),
                        value: "0.25".into(),
                        kind: ParameterKind::Scalar,
                        location: instance.location.clone(),
                    });
                let error = model.instance_parameters(&instance, 1.).unwrap_err();
                assert!(
                    error.to_string().contains("ask-only"),
                    "{}: {error}",
                    parameter.name
                );
            } else {
                assert!(
                    variant
                        .parameter(ParameterScope::Instance, parameter.name)
                        .is_some()
                );
                let assignment = match parameter.input_type {
                    InputType::Real => format!("{}=0.25", parameter.name),
                    InputType::Integer => format!("{}=1", parameter.name),
                    InputType::Flag => parameter.name.to_owned(),
                    InputType::RealVector => "ic=(0.1,0.2,-0.3)".into(),
                    InputType::String => panic!("unexpected instance string"),
                };
                assert!(
                    inputs(&format!("version={version}"), &assignment)
                        .unwrap()
                        .1
                        .get(parameter.name)
                        .is_some(),
                    "{assignment}"
                );
            }
        }
    }
}

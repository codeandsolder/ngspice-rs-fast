use super::*;
use crate::devices::ModelResolver;
use crate::devices::bsim3::{Access, model_parameters, parameters};
use crate::netlist::{Parser, source::parse_deck_text};
use std::path::Path;

#[test]
fn producer_preserves_the_native_model_setter_catalog_and_values() {
    let cases = [
        "nmos level=8",
        "pmos level=49 tnom=50 vth0=-0.7 vtho=-0.55 nch=1e24 ngate=1e25",
        "nmos level=8 pmos nmos capmod=3 nqsmod=7 acnqsmod=-3 tox=4n version=3.30",
        "nmos level=8 tnom=-0 vth0=0.4 vtho=0.6 lnch=1e21 wnch=1e22 pnch=1e23",
    ];
    for card in cases {
        let text =
            format!("BSIM3 producer binding\nm1 d g s b m l=1u w=2u\n.model m {card}\n.end\n");
        let deck = Parser::new()
            .parse_deck(&parse_deck_text(Path::new("producer.cir"), &text))
            .unwrap();
        let model_catalog = ModelResolver::new(&deck.models).unwrap();
        let resolved = model_catalog.resolve(&deck.devices[0]).unwrap().unwrap();
        let inputs = model_parameters(&resolved).unwrap();
        let context = ModelContext::new(27., 42.);
        let physical = inputs.physical_model(&context).unwrap();
        let defaults = physical.setup.defaults();
        assert_eq!(defaults.polarity, inputs.polarity);
        for parameter in parameters::MODEL
            .iter()
            .filter(|p| p.access != Access::Output)
        {
            assert!(
                ModelVariant::Bsim3V33
                    .parameter(ParameterScope::Model, parameter.name)
                    .is_some(),
                "{}",
                parameter.name
            );
        }
        for applied in inputs.inputs.applied() {
            if let Value::Real(value) = applied.value {
                // The last alias/setter wins before physical defaults.
                if inputs
                    .inputs
                    .get(applied.parameter.name)
                    .is_some_and(|last| std::ptr::eq(last, applied))
                {
                    assert_eq!(
                        defaults.get(applied.parameter.name).map(Real::to_bits),
                        Some(value.to_bits()),
                        "{card}: {}",
                        applied.parameter.name
                    );
                }
            }
        }
    }
}

#[test]
fn producer_occurrence_binding_preserves_order_omission_scale_and_ic() {
    let text = "BSIM3 occurrence binding\n\
m1 d g s b m l=2u ad=3p ic=(0.2,0.3,-0.4) icvgs=0.8\n\
m2 d g s b m nrd=0 nrs=0 m=2\n\
.model m nmos level=8 l=1u w=4u m=9 rsh=25\n.end\n";
    let deck = Parser::new()
        .parse_deck(&parse_deck_text(Path::new("producer.cir"), text))
        .unwrap();
    let model_catalog = ModelResolver::new(&deck.models).unwrap();
    let resolved = model_catalog.resolve(&deck.devices[0]).unwrap().unwrap();
    let model = model_parameters(&resolved).unwrap();
    let mut context = ModelContext::new(27., 27.);
    context.geometry_scale = 2.;
    let mut physical = model.physical_model(&context).unwrap();
    let bound = model
        .instance_parameters(&deck.devices[0], context.geometry_scale)
        .unwrap();
    let inputs =
        occurrence_inputs(&bound, &deck.devices[0].location, ModelVariant::Bsim3V33).unwrap();
    for (name, value) in [
        ("l", 4e-6),
        ("w", 8e-6),
        ("ad", 12e-12),
        ("icvds", 0.2),
        ("icvgs", 0.8),
        ("icvbs", -0.4),
    ] {
        let slot = ModelVariant::Bsim3V33
            .parameter(ParameterScope::Instance, name)
            .unwrap()
            .slot;
        let Some(ParameterValue::Real(actual)) = inputs.get_slot(slot) else {
            panic!("missing {name}")
        };
        assert!(
            (actual - value).abs() <= value.abs() * 1e-15,
            "{name}: {actual}"
        );
    }
    let m = ModelVariant::Bsim3V33
        .parameter(ParameterScope::Instance, "m")
        .unwrap()
        .slot;
    assert!(inputs.get_slot(m).is_none());
    let (first, prepared) = physical
        .compile_occurrence(&deck.devices[0], [1; 16])
        .unwrap();
    let (second, _) = physical
        .compile_occurrence(&deck.devices[1], [2; 16])
        .unwrap();
    assert_eq!(first.descriptor().equations.len(), 6);
    assert_eq!(second.descriptor().equations.len(), 4);
    assert!(
        !first
            .descriptor()
            .parameters
            .iter()
            .any(|slot| slot.name == "m")
    );
    assert_eq!(
        second
            .descriptor()
            .parameters
            .iter()
            .find(|slot| slot.name == "m")
            .unwrap()
            .default,
        2.
    );
    let mut point = model_kernel_api::PointBuffer::new(first.descriptor().equations.len()).unwrap();
    first
        .evaluate(
            &prepared,
            &[1., 1.5, 0., -0.1, 0.9, 0.01],
            &mut point.point(),
        )
        .unwrap();
    let point = point.point();
    assert!(point.current.iter().all(|value| value.is_finite()));
    assert!(point.charge.iter().all(|value| value.is_finite()));
    assert!(point.current.iter().sum::<Real>().abs() < 1e-15);
    assert!(point.charge.iter().sum::<Real>().abs() < 1e-25);
}

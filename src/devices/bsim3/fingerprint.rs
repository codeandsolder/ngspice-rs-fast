//! Shared ordered physical-occurrence identity. Release-specific setup and
//! history prefixes are supplied by the device adapter before the common
//! model, instance and thermal context are encoded.

use super::{Inputs, ModelParameters, Value};
use crate::devices::ModelContext;
use sha2::{Digest, Sha256};

fn hash_inputs(hash: &mut Sha256, inputs: &Inputs) {
    for input in inputs.applied() {
        hash.update((input.parameter.name.len() as u64).to_le_bytes());
        hash.update(input.parameter.name.as_bytes());
        match &input.value {
            Value::Real(v) => {
                hash.update([0]);
                hash.update(v.to_bits().to_le_bytes());
            }
            Value::Integer(v) => {
                hash.update([1]);
                hash.update(v.to_le_bytes());
            }
            Value::Flag(v) => hash.update([2, u8::from(*v)]),
            Value::String(v) => {
                hash.update([3]);
                hash.update((v.len() as u64).to_le_bytes());
                hash.update(v.as_bytes());
            }
            Value::InitialConditions(values) => {
                hash.update([4]);
                hash.update((values.len() as u64).to_le_bytes());
                for value in values {
                    hash.update(value.to_bits().to_le_bytes());
                }
            }
        }
    }
}

pub(super) fn finish(
    mut hash: Sha256,
    params: &ModelParameters,
    inputs: &Inputs,
    context: &ModelContext,
) -> [u8; 16] {
    hash.update(params.polarity.to_le_bytes());
    hash_inputs(&mut hash, &params.inputs);
    hash.update(b"occurrence");
    hash_inputs(&mut hash, inputs);
    hash.update(context.nominal_temperature.to_bits().to_le_bytes());
    hash.update(context.temperature.to_bits().to_le_bytes());
    hash.update(context.gmin.to_bits().to_le_bytes());
    let digest = hash.finalize();
    let mut fingerprint = [0; 16];
    fingerprint.copy_from_slice(&digest[..16]);
    fingerprint
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        devices::{ModelResolver, bsim3::model_parameters},
        netlist::{Parser, source::parse_deck_text},
        primitives::SpiceResult,
    };
    use std::path::Path;

    fn identity(
        model: &str,
        instance: &str,
        context: &ModelContext,
        prefix: &[u8],
    ) -> SpiceResult<[u8; 16]> {
        let source = format!(
            "Ordered occurrence identity\nm1 d g s b m {instance}\n.model m nmos level=8 {model}\n.end\n"
        );
        let deck =
            Parser::new().parse_deck(&parse_deck_text(Path::new("identity.cir"), &source))?;
        let resolver = ModelResolver::new(&deck.models)?;
        let resolved = resolver.resolve(&deck.devices[0])?.unwrap();
        let params = model_parameters(&resolved)?;
        let occurrence = params.instance_parameters(&deck.devices[0], context.geometry_scale)?;
        let mut hash = Sha256::new();
        hash.update(prefix);
        Ok(finish(hash, &params, &occurrence, context))
    }

    #[test]
    fn identity_retains_order_and_context_after_release_prefix() -> SpiceResult<()> {
        let context = ModelContext::new(27., 27.);
        let model = "version=3.0 tox=4n vth0=.5 vth0=.6";
        let instance = "l=1u w=2u m=2";
        let prefix = b"bsim3/native/v0";
        let reference = identity(model, instance, &context, prefix)?;
        assert_eq!(reference, identity(model, instance, &context, prefix)?);
        assert_ne!(
            reference,
            identity("version=3.0 tox=4n vth0=.6", instance, &context, prefix)?
        );
        assert_ne!(
            reference,
            identity(model, "w=2u l=1u m=2", &context, prefix)?
        );
        assert_ne!(
            reference,
            identity(model, instance, &ModelContext::new(77., 27.), prefix)?
        );
        assert_ne!(
            reference,
            identity(model, instance, &ModelContext::new(27., 77.), prefix)?
        );
        let mut modified = context;
        modified.gmin = 1e-9;
        assert_ne!(reference, identity(model, instance, &modified, prefix)?);
        assert_ne!(
            reference,
            identity(model, instance, &context, b"bsim3/native/5")?
        );
        Ok(())
    }
}

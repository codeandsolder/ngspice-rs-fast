//! Common analysis capabilities for the heterostructure FET families.
// The corresponding C initialization tables leave DEVnoise and DEVdisto
// null; these devices contribute only their small-signal matrices to disto.
macro_rules! heterostructure_identity {
    ($count:expr, [$qgs:expr, $qgd:expr]) => {
        $crate::devices::jfet::identity::fet_identity!('z', $count, [$qgs, $qgd]);
        fn noise(
            &self,
            _context: &$crate::devices::noise::NoiseContext<'_>,
            _sources: &mut Vec<$crate::devices::noise::NoiseSource>,
        ) -> SpiceResult<$crate::devices::noise::DeviceNoise<'_>> {
            Ok($crate::devices::noise::DeviceNoise::Noiseless)
        }
        fn distortion(
            &self,
            _context: &$crate::devices::distortion::DistortionContext<'_>,
        ) -> SpiceResult<$crate::devices::distortion::DeviceDistortion> {
            Ok($crate::devices::distortion::DeviceDistortion::Linear)
        }
    };
    // HFET1/2 share one instance temperature and scalar ask contract.
    (hfet, $count:expr, [$qgs:expr, $qgd:expr]) => {
        fn preparation_dependencies(&self) -> crate::devices::models::PreparationDependencies {
            crate::devices::models::PreparationDependencies::TEMPERATURE
        }
        $crate::devices::hfet::identity::heterostructure_identity!($count, [$qgs, $qgd]);
        fn validate_dc_inputs(&self, context: &ModelContext) -> SpiceResult<()> {
            self.derived(context.temperature).map(|_| ())
        }
        fn observation_parameter(
            &self,
            key: &str,
            context: &ModelContext,
        ) -> SpiceResult<Option<Real>> {
            Ok(self
                .instance
                .observation_parameter(key, &self.initial, context.temperature))
        }
    };
}
pub(super) use heterostructure_identity;

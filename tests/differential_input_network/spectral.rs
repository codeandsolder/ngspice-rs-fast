//! Equivalent differential voltage-noise transport, independently compared
//! against ordinary circuit AC solutions of the same physical network.

use super::{ONE, PHASE_SCALE, at, circuit, close, phase, run, spec};
use ngspice_rs::{
    analysis::AnalysisContext,
    devices::code_model::{
        input_network::{DifferentialInputSpec, InputSpectralLoading, PreparedDifferentialInput},
        rational::LoadedVoltageSpec,
    },
    primitives::{AnalysisKind, Complex, SpiceResult},
};
use std::f64::consts::TAU;

const DRIVE: &str = "vplus plus 0 dc 0.5 ac 0.5\n\
                     vminus minus 0 dc -0.5 ac -0.5\n\
                     vdd dd 0 0\nvss ss 0 0";

fn compare(
    material: &PreparedDifferentialInput,
    physical: &PreparedDifferentialInput,
    loading: InputSpectralLoading,
    gmin: f64,
) -> SpiceResult<()> {
    let context = AnalysisContext {
        gmin,
        ..Default::default()
    };
    let mut instance = circuit(DRIVE, physical)?;
    let plot = run(
        &mut instance,
        AnalysisKind::Ac,
        &["dec", "6", "1", "1gig"],
        &context,
    )?;
    for index in 0..plot.point_count() {
        let omega = TAU * at(&plot, "frequency", index).re;
        let expected = at(&plot, "v(senseplus)", index) - at(&plot, "v(senseminus)", index);
        let actual = material.differential_response(omega, gmin, loading)?;
        close(actual, expected);
        close(
            material.differential_response(-omega, gmin, loading)?,
            expected.conj(),
        );
    }
    let plot = run(&mut instance, AnalysisKind::OperatingPoint, &[], &context)?;
    let expected = at(&plot, "v(senseplus)", 0) - at(&plot, "v(senseminus)", 0);
    close(material.differential_response(0., gmin, loading)?, expected);
    Ok(())
}

#[test]
fn spectral_projection_matches_native_ac_and_dc_for_all_topologies() -> SpiceResult<()> {
    for compensation in [false, true] {
        for buffer in [false, true] {
            for asymmetric in [false, true] {
                let mut input = spec(compensation, buffer);
                if asymmetric {
                    input.rail_capacitance = [[2e-8, 3e-8], [5e-8, 7e-8]];
                    input.damping_scale = 3.;
                }
                let physical = PreparedDifferentialInput::prepare(input)?;
                let unloaded = PreparedDifferentialInput::prepare(DifferentialInputSpec {
                    rail_capacitance: [[0.; 2]; 2],
                    differential_capacitance: 0.,
                    ..input
                })?;
                for gmin in [0., 1e-12, 1e4] {
                    compare(&physical, &physical, InputSpectralLoading::Physical, gmin)?;
                    compare(&physical, &unloaded, InputSpectralLoading::Unloaded, gmin)?;
                }
            }
        }
    }
    Ok(())
}

#[test]
fn spectral_projection_retains_load_stabilized_open_loop_poles() -> SpiceResult<()> {
    let integrator = LoadedVoltageSpec {
        transfer_numerator: &[1.],
        impedance_numerator: &[1.],
        denominator: &[1., 0.],
        frequency_scale: PHASE_SCALE,
        initial: None,
    };
    let input = spec(true, false);
    let gmin = 1e4;
    let material = PreparedDifferentialInput::prepare(DifferentialInputSpec {
        compensation: Some(integrator),
        ..input
    })?;
    compare(&material, &material, InputSpectralLoading::Physical, gmin)?;
    assert!(
        material
            .differential_response(0., gmin, InputSpectralLoading::Unloaded)
            .is_err()
    );

    // A genuine imaginary-axis open-loop pole is not a pole after loading.
    let resonance = PreparedDifferentialInput::prepare(DifferentialInputSpec {
        compensation: Some(LoadedVoltageSpec {
            denominator: &[1., 0., 1.],
            ..integrator
        }),
        ..input
    })?;
    let context = AnalysisContext {
        gmin,
        ..Default::default()
    };
    let mut instance = circuit(DRIVE, &resonance)?;
    let frequency = (PHASE_SCALE / TAU).to_string();
    let plot = run(
        &mut instance,
        AnalysisKind::Ac,
        &["lin", "1", &frequency, &frequency],
        &context,
    )?;
    let expected = at(&plot, "v(senseplus)", 0) - at(&plot, "v(senseminus)", 0);
    close(
        resonance.differential_response(PHASE_SCALE, gmin, InputSpectralLoading::Physical)?,
        expected,
    );
    assert!(
        resonance
            .differential_response(PHASE_SCALE, gmin, InputSpectralLoading::Unloaded)
            .is_err()
    );
    Ok(())
}

#[test]
fn spectral_projection_preserves_high_frequency_range_and_validates_domain() -> SpiceResult<()> {
    let input = DifferentialInputSpec {
        compensation: Some(phase()),
        buffer: None,
        rail_capacitance: [[0.; 2]; 2],
        differential_capacitance: 0.,
        damping_scale: 1.,
    };
    let material = PreparedDifferentialInput::prepare(input)?;
    // Direct powers would overflow well before this frequency. The
    // normalized high-frequency response still has a representable real
    // part (the leading 1/z^2 term of this strictly proper transfer).
    let omega = 1e155;
    let normalized = omega / PHASE_SCALE;
    let expected = -normalized.recip().powi(2) / 31.25;
    let actual = material.differential_response(omega, 0., InputSpectralLoading::Physical)?;
    assert!((actual.re / expected - 1.).abs() <= 1e-12);
    assert_eq!(
        material.differential_response(0., 0., InputSpectralLoading::Unloaded)?,
        ONE,
    );
    for (frequency, gmin) in [(f64::INFINITY, 0.), (0., -1.), (0., f64::NAN)] {
        assert!(
            material
                .differential_response(frequency, gmin, InputSpectralLoading::Physical)
                .is_err()
        );
    }

    // An order-zero transfer can have a signed feedthrough and zero
    // output impedance. Its response is not a special-case frequency table.
    let constant = PreparedDifferentialInput::prepare(DifferentialInputSpec {
        compensation: Some(LoadedVoltageSpec {
            transfer_numerator: &[-2.],
            impedance_numerator: &[0.],
            denominator: &[1.],
            ..phase()
        }),
        ..input
    })?;
    assert_eq!(
        constant.differential_response(omega, 0., InputSpectralLoading::Physical)?,
        Complex::real(-2.),
    );
    Ok(())
}

#[test]
fn spectral_projection_retains_weakly_loaded_channel_under_extreme_imbalance() -> SpiceResult<()> {
    for rail_capacitance in [[[1e20, 0.], [1e-20, 0.]], [[1e-20, 0.], [1e20, 0.]]] {
        let input = DifferentialInputSpec {
            compensation: None,
            buffer: Some(
                ngspice_rs::devices::code_model::input_network::InputBufferPole {
                    resistance: 1.,
                    capacitance: 0.,
                },
            ),
            rail_capacitance,
            differential_capacitance: 0.,
            damping_scale: 1.,
        };
        let material = PreparedDifferentialInput::prepare(input)?;
        // The channel with the enormous shunt approaches zero response;
        // the lightly loaded channel remains approximately one half.
        // Common/difference subtraction must not erase the latter.
        close(
            material.differential_response(0., 1., InputSpectralLoading::Physical)?,
            Complex::real(0.5),
        );
        let coupled = PreparedDifferentialInput::prepare(DifferentialInputSpec {
            differential_capacitance: 1.,
            ..input
        })?;
        close(
            coupled.differential_response(0., 1., InputSpectralLoading::Physical)?,
            Complex::real(0.25),
        );
    }
    Ok(())
}

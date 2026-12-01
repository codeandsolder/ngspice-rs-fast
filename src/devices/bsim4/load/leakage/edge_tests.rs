//! Independent edge-law witnesses. The local C stamp basis and the physical
//! voltage germ deliberately differ for the newer body-factor law.
use super::*;
use crate::maths::taylor::{Jet, differential::Differential};

const OXIDE: f64 = 4e-9;
const WIDTH: f64 = 2e-6;
const SHIFT: f64 = 0.13;
const GATE_SLOPE: f64 = 0.8;
const CLAMP: f64 = -0.02;

const DRAIN: EdgeLeakage = EdgeLeakage {
    amplitude: 2e-4,
    field: 1.7e8,
    body: 0.002,
    offset: 0.2,
    gate: 0.7,
    shift: 0.1,
    exponent: 0.07,
};
const SOURCE: EdgeLeakage = EdgeLeakage {
    amplitude: 7e-5,
    field: 3.2e8,
    body: 0.004,
    offset: 0.35,
    gate: 1.2,
    shift: -0.05,
    exponent: -0.04,
};

fn model(mode: i32, material: i32) -> Model {
    Model {
        gidlMod: mode,
        mtrlMod: material,
        gidlclamp: CLAMP,
        ..Model::default()
    }
}

fn size() -> SizeParam {
    SizeParam {
        weffCJ: WIDTH,
        vfbsd: SHIFT,
        ..SizeParam::default()
    }
}

fn close(actual: f64, expected: f64, relative: f64, absolute: f64) {
    let tolerance = relative.mul_add(expected.abs(), absolute);
    assert!(
        actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
        "{actual:.17e} != {expected:.17e}, tolerance {tolerance:e}"
    );
}

/// Independently evaluate the original scalar C law, without the
/// constitutive arithmetic or its derivatives. The coordinates here are
/// gate effective voltage, edge-to-opposite voltage and body-to-edge voltage.
fn reference(mode: i32, material: i32, p: EdgeLeakage, [gate, edge, junction]: [f64; 3]) -> f64 {
    let gate_factor = if mode == 0 { 1. } else { p.gate };
    let material_shift = if material == 0 { 0. } else { SHIFT };
    let numerator = (-gate_factor).mul_add(gate, edge) - p.offset + material_shift;
    let drive = numerator / OXIDE;
    if drive <= 0. || p.amplitude <= 0. || p.field <= 0. {
        return 0.;
    }
    let enhancement = if mode == 0 {
        if junction > 0. || p.body <= 0. {
            return 0.;
        }
        let reverse = -junction.powi(3);
        reverse / (p.body + reverse)
    } else {
        if p.body < 0. {
            return 0.;
        }
        let body = (junction - p.shift).min(CLAMP);
        let argument = p.exponent / body;
        if argument < EXPL_THRESHOLD {
            argument.exp()
        } else {
            MAX_EXPL
        }
    };
    let argument = p.field / drive;
    let transmission = if argument < EXPL_THRESHOLD {
        (-argument).exp()
    } else {
        MIN_EXPL
    };
    p.amplitude * WIDTH * drive * transmission * enhancement
}

fn evaluate(
    mode: i32,
    material: i32,
    parameters: EdgeLeakage,
    [gate, edge, junction]: [f64; 3],
) -> SpiceResult<Local<f64, 3>> {
    edge_leakage(
        &model(mode, material),
        &size(),
        &edge,
        (gate, GATE_SLOPE),
        junction,
        parameters,
        OXIDE,
    )
}

#[test]
fn both_modes_and_materials_match_independent_values_and_local_derivatives() -> SpiceResult<()> {
    for mode in [0, 1] {
        for material in [0, 1] {
            for parameters in [DRAIN, SOURCE] {
                for bias in [[-0.8, 0.9, -0.6], [-0.45, 0.3, -0.3], [-1.4, -0.15, -0.8]] {
                    let actual = evaluate(mode, material, parameters, bias)?;
                    let expected = reference(mode, material, parameters, bias);
                    close(actual.value, expected, 3e-14, 1e-100);
                    assert!(expected > 0.);
                    // In mode zero the body-to-edge voltage moves with the
                    // edge voltage. Mode one keeps it independent in the
                    // historical local stamp, but the outer physical germ
                    // still contains its terminal dependence.
                    for (coordinate, partial) in actual.partials.into_iter().enumerate() {
                        let perturb = |delta: f64| {
                            let mut point = bias;
                            match coordinate {
                                0 => point[0] = GATE_SLOPE.mul_add(delta, point[0]),
                                1 => {
                                    point[1] += delta;
                                    if mode == 0 {
                                        point[2] -= delta;
                                    }
                                }
                                _ => point[2] += delta,
                            }
                            reference(mode, material, parameters, point)
                        };
                        let step = 1e-6;
                        let derivative = (perturb(step) - perturb(-step)) / (2. * step);
                        close(partial, derivative, 3e-6, expected.abs() * 1e-9);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn threshold_and_admission_boundaries_keep_mode_specific_semantics() -> SpiceResult<()> {
    for mode in [0, 1] {
        let parameters = EdgeLeakage {
            gate: 1.,
            offset: 0.,
            ..DRAIN
        };
        for edge in [-0.1, 0., 0.1] {
            let actual = evaluate(mode, 0, parameters, [0., edge, -0.3])?;
            close(
                actual.value,
                reference(mode, 0, parameters, [0., edge, -0.3]),
                3e-14,
                0.,
            );
            assert_eq!(actual.value > 0., edge > 0.);
        }
        for disabled in [
            EdgeLeakage {
                amplitude: 0.,
                ..parameters
            },
            EdgeLeakage {
                field: 0.,
                ..parameters
            },
            EdgeLeakage {
                body: -1.,
                ..parameters
            },
        ] {
            let result = evaluate(mode, 0, disabled, [-0.6, 0.9, -0.3])?;
            assert_eq!(result.value, 0.);
            assert_eq!(result.partials, [0.; 3]);
        }
        let zero_body = EdgeLeakage {
            body: 0.,
            ..parameters
        };
        let result = evaluate(mode, 0, zero_body, [-0.6, 0.9, -0.3])?;
        assert_eq!(result.value > 0., mode != 0);
        let forward = evaluate(mode, 0, parameters, [-0.6, 0.9, 0.01])?;
        assert_eq!(forward.value > 0., mode != 0);
        // Probe the transmission exponent above and below its limit.
        for ratio in [1e-6, 1., 99.9, 100., 100.1, 1e8] {
            let edge = parameters.field * OXIDE / ratio;
            let point = [0., edge, -0.3];
            let result = evaluate(mode, 0, parameters, point)?;
            close(
                result.value,
                reference(mode, 0, parameters, point),
                5e-14,
                1e-100,
            );
            assert!(result.partials.iter().all(|value| value.is_finite()));
        }
    }
    Ok(())
}

#[test]
fn body_clamp_preserves_reference_stamp_but_flattens_physical_germ() -> SpiceResult<()> {
    // At and above the body clamp, the C local body stamp is deliberately
    // retained. The outer Taylor germ must instead follow the actual
    // constant enhancement; at the boundary it uses the one-sided branch.
    for parameters in [DRAIN, SOURCE] {
        let mode = model(1, 0);
        let prepared = size();
        let body_at_clamp = parameters.shift + CLAMP;
        let scalar = evaluate(1, 0, parameters, [-0.6, 0.9, body_at_clamp + 0.1])?;
        assert_ne!(scalar.partials[2], 0.);
        for (junction, direction, clamped) in [
            (body_at_clamp + 0.1, 1., true),
            (body_at_clamp - 0.1, 1., false),
        ] {
            let voltage = Differential::<1>::constant(4, 0.9);
            let gate = Differential::<1>::constant(4, -0.6);
            let junction = Differential::<1>::variable(0, Jet::affine(4, junction, direction))?;
            let result = edge_leakage(
                &mode,
                &prepared,
                &voltage,
                (gate, GATE_SLOPE),
                junction,
                parameters,
                OXIDE,
            )?;
            let coefficients = result.value.value.coefficients();
            if clamped {
                close(coefficients[0], scalar.value, 3e-14, 0.);
                assert!(coefficients[1..].iter().all(|&value| value == 0.));
                close(result.partials[2], scalar.partials[2], 3e-14, 0.);
            } else {
                close(coefficients[1], result.partials[2], 3e-14, 0.);
                assert_ne!(coefficients[1], 0.);
            }
        }
    }
    Ok(())
}

#[test]
fn clamp_boundary_selects_the_directional_germ() -> SpiceResult<()> {
    for parameters in [DRAIN, SOURCE] {
        let parameters = EdgeLeakage {
            shift: 0.,
            ..parameters
        };
        let mode = model(1, 0);
        let prepared = size();
        let scalar = evaluate(1, 0, parameters, [-0.6, 0.9, CLAMP])?;
        assert_ne!(scalar.partials[2], 0.);
        for direction in [-1., 1.] {
            let voltage = Differential::<1>::constant(4, 0.9);
            let gate = Differential::<1>::constant(4, -0.6);
            let junction = Differential::<1>::variable(0, Jet::affine(4, CLAMP, direction))?;
            let result = edge_leakage(
                &mode,
                &prepared,
                &voltage,
                (gate, GATE_SLOPE),
                junction,
                parameters,
                OXIDE,
            )?;
            let coefficients = result.value.value.coefficients();
            close(coefficients[0], scalar.value, 3e-14, 0.);
            close(result.partials[2], scalar.partials[2], 3e-14, 0.);
            if direction > 0. {
                assert!(coefficients[1..].iter().all(|&value| value == 0.));
            } else {
                close(coefficients[1], direction * scalar.partials[2], 3e-14, 0.);
            }
        }
    }
    Ok(())
}

#[test]
fn body_exponential_tails_have_zero_body_partial() -> SpiceResult<()> {
    for exponent in [-3., 30.] {
        let parameters = EdgeLeakage {
            shift: 0.,
            exponent,
            ..DRAIN
        };
        let point = [-0.6, 0.9, CLAMP];
        let result = evaluate(1, 0, parameters, point)?;
        close(result.value, reference(1, 0, parameters, point), 3e-14, 0.);
        assert_eq!(result.partials[2], 0.);
        assert_eq!(result.value > 0., exponent < 0.);
    }
    Ok(())
}

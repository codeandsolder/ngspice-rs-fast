//! Local analytic continuation of a selected simple polynomial root.
//! Coefficients are in descending order, excluding the monic leading term.
use super::{Jet, differential::Differential};
use crate::primitives::{Real, SpiceError, SpiceResult};

/// Horner value and derivative at a common argument. This is the defining
/// polynomial, not the numerical algorithm that selected its scalar root.
fn evaluate(x: &Jet, coefficients: &[Jet]) -> (Jet, Jet) {
    let mut value = Jet::constant(x.order(), 1.);
    let mut slope = Jet::constant(x.order(), 0.);
    for coefficient in coefficients {
        slope = slope.multiply(x).add(&value);
        value = value.multiply(x).add(coefficient);
    }
    (value, slope)
}

/// Reject a seed which is not a floating-point root or whose derivative is
/// indistinguishable from zero at the working precision. The bound scales
/// with the actual Horner terms, rather than an absolute voltage tolerance.
fn certify(seed: Real, coefficients: &[Jet]) -> SpiceResult<()> {
    let mut value: Real = 1.;
    let mut slope: Real = 0.;
    let mut magnitude: Real = 1.;
    let mut slope_magnitude: Real = 0.;
    let x = seed.abs();
    let mut operations = 0.;
    for coefficient in coefficients {
        slope = slope.mul_add(seed, value);
        value = value.mul_add(seed, coefficient.value());
        slope_magnitude = slope_magnitude.mul_add(x, magnitude);
        magnitude = magnitude.mul_add(x, coefficient.value().abs());
        operations += 4.;
    }
    // The usual gamma_n bound for rounded elementary operations. Include
    // both the fused Horner chain and formation of its error magnitude.
    let error = operations * Real::EPSILON;
    let gamma = error / (1. - error);
    if !(seed.is_finite()
        && value.is_finite()
        && slope.is_finite()
        && magnitude.is_finite()
        && slope_magnitude.is_finite()
        && value.abs() <= gamma * magnitude
        && slope.abs() > gamma * slope_magnitude)
    {
        return Err(SpiceError::circuit(
            "implicit polynomial root is not a certified simple floating-point root",
        ));
    }
    Ok(())
}

/// Lift a selected scalar root through the implicit function theorem. Each
/// Newton step doubles the number of correct formal coefficients. The
/// constant coefficient stays fixed: its residual is just scalar roundoff.
/// Partial derivatives use `-P_parameter/P_root`, including the complete
/// time dependence of both terms.
#[expect(
    clippy::redundant_pub_crate,
    reason = "crate-restricted visibility is required by the unreachable_pub lint"
)]
pub(crate) fn simple_root<const N: usize>(
    seed: Real,
    coefficients: &[Differential<N>],
) -> SpiceResult<Differential<N>> {
    let Some(first) = coefficients.first() else {
        return Err(SpiceError::circuit("empty implicit polynomial"));
    };
    let order = first.value.order();
    if coefficients.iter().any(|c| {
        c.value.order() != order || c.gradient.iter().flatten().any(|g| g.order() != order)
    }) {
        return Err(SpiceError::circuit(
            "inconsistent implicit polynomial order",
        ));
    }
    let values: Vec<_> = coefficients.iter().map(|c| c.value.clone()).collect();
    certify(seed, &values)?;
    let mut root = Jet::constant(0, seed);
    // Truncate each doubling step to the coefficient range it can solve.
    // This avoids repeatedly evaluating the final-order polynomial.
    while root.order() < order {
        let next = (2 * root.order() + 1).min(order);
        root.resize_order(next);
        let local: Vec<_> = values
            .iter()
            .map(|value| {
                let mut local = Jet::constant(next, 0.);
                local
                    .coefficients
                    .copy_from_slice(&value.coefficients[..=next]);
                local.active_len = value.active_len.min(next + 1);
                local
            })
            .collect();
        let (residual, slope) = evaluate(&root, &local);
        let correction = residual.with_value(0.).divide(&slope)?;
        root = root.add(&correction.scale(-1.)).with_value(seed);
    }
    let (_, slope) = evaluate(&root, &values);
    let mut gradient = std::array::from_fn(|_| None);
    for (coordinate, partial) in gradient.iter_mut().enumerate() {
        let mut numerator: Option<Jet> = None;
        for coefficient in coefficients {
            numerator = match (numerator, &coefficient.gradient[coordinate]) {
                (Some(sum), Some(term)) => Some(sum.multiply(&root).add(term)),
                (Some(sum), None) => Some(sum.multiply(&root)),
                (None, term) => term.clone(),
            };
        }
        *partial = numerator.map(|p| p.scale(-1.).divide(&slope)).transpose()?;
    }
    root.check()?;
    Ok(Differential {
        value: root,
        gradient,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn simple_polynomial_root_preserves_value_and_partial_jets_to_order_64() -> SpiceResult<()> {
        // P=(x^2-a)(x^2+b), selected positive or negative sqrt(a).
        type D = Differential<2>;
        let a = D::variable(0, Jet::affine(64, 4., 0.3))?;
        let b = D::variable(1, Jet::affine(64, 3., -0.2))?;
        let zero = D::constant(64, 0.);
        let coefficients = [
            zero.clone(),
            b.clone().add(&a.clone().scale(-1.)),
            zero,
            a.clone().multiply(&b).scale(-1.),
        ];
        for sign in [-1., 1.] {
            let root = simple_root(sign * 2., &coefficients)?;
            let expected = a.clone().sqrt()?.scale(sign);
            for (actual, expected) in std::iter::once((&root.value, &expected.value)).chain(
                root.gradient
                    .iter()
                    .zip(&expected.gradient)
                    .filter_map(|(a, b)| a.as_ref().zip(b.as_ref())),
            ) {
                for (&actual, &expected) in
                    actual.coefficients().iter().zip(expected.coefficients())
                {
                    assert!(
                        (actual - expected).abs() <= 2e-15f64.mul_add(expected.abs(), 1e-30),
                        "{actual:e} != {expected:e}"
                    );
                }
            }
            let independent = root.gradient[1].as_ref().unwrap();
            assert!(independent.coefficients().iter().all(|v| v.abs() < 1e-16));
        }
        Ok(())
    }

    #[test]
    fn rejects_multiple_and_inaccurate_roots_at_any_coefficient_scale() {
        type D = Differential<1>;
        for scale in [1e-6, 1., 1e6] {
            let coefficients = [D::constant(4, -2. * scale), D::constant(4, scale * scale)];
            assert!(simple_root(scale, &coefficients).is_err());
            let coefficients = [D::constant(4, 0.), D::constant(4, -scale * scale)];
            assert!(simple_root(scale * 1.01, &coefficients).is_err());
            assert!(simple_root(scale, &coefficients).is_ok());
        }
    }
}

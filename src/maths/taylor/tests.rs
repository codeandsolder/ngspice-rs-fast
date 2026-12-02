//! Exercise the solver storage and the producer storage through the same
//! coefficient contract, including unequal orders and regular/singular germs.
use super::{Constitutive, Jet, MAX_ORDER, differential::Differential};
use crate::primitives::{Real, SpiceError, SpiceResult};
use model_kernel_api::taylor::arithmetic::{Scalar, Series};
use std::cmp::Ordering;

fn series(jet: &Jet) -> SpiceResult<Series> {
    Series::from_coefficients(jet.coefficients().iter().copied())
        .map_err(|error| SpiceError::circuit(error.to_string()))
}

fn identical(native: &Jet, prepared: &Series) {
    assert_eq!(native.order(), prepared.order());
    for (degree, &value) in native.coefficients().iter().enumerate() {
        assert_eq!(
            value.to_bits(),
            prepared.coefficient(degree).to_bits(),
            "coefficient {degree}: {value:e} != {:e}",
            prepared.coefficient(degree)
        );
    }
}

fn germ(order: usize, primal: Real, scale: Real) -> SpiceResult<Jet> {
    let mut coefficients = vec![primal];
    coefficients.extend((1_u32..).take(order).map(|degree| {
        let sign = if degree.is_multiple_of(2) { -1. } else { 1. };
        sign * scale / f64::from(degree).powi(3)
    }));
    Jet::from_coefficients(coefficients)
}

#[test]
fn native_and_prepared_coefficient_storage_agree_at_every_order() -> SpiceResult<()> {
    for order in 0..=MAX_ORDER {
        let lhs = germ(order, 2., 0.125)?;
        let a = series(&lhs)?;
        identical(&lhs.exp(), &a.exp());
        identical(&lhs.sqrt()?, &a.sqrt());
        identical(&lhs.ln()?, &a.ln());
        identical(&lhs.tanh(), &a.tanh());
        for rhs_order in [0, order / 2, order, MAX_ORDER - order] {
            let rhs = germ(rhs_order, 1.25, -0.0625)?;
            let b = series(&rhs)?;
            let addend = germ(order / 3, 0.75, 0.03125)?;
            let c = series(&addend)?;
            identical(&lhs.clone().add(&rhs), &(a + b));
            identical(&lhs.clone().midpoint(&rhs), &a.midpoint(b));
            identical(&lhs.multiply(&rhs), &(a * b));
            identical(&lhs.divide(&rhs)?, &(a / b));
            identical(&lhs.mul_add(&rhs, &addend), &a.mul_add(b, c));
        }
    }
    Ok(())
}

#[test]
fn native_germ_branch_and_domain_contract() -> SpiceResult<()> {
    for (coefficients, expected) in [
        (vec![-0., 0., -0.], Ordering::Equal),
        (vec![0., -0., Real::from_bits(1)], Ordering::Greater),
        (vec![-0., 0., -Real::from_bits(1)], Ordering::Less),
    ] {
        let jet = Jet::from_coefficients(coefficients)?;
        let prepared = series(&jet)?;
        assert_eq!(jet.compare(0.), Some(expected));
        assert_eq!(jet.compare(0.), prepared.compare(0.));
        assert_eq!(jet.direction(), expected);
    }
    let signed_zero = Jet::from_coefficients(vec![-0., -0., 0.])?;
    identical(&signed_zero.sqrt()?, &series(&signed_zero)?.sqrt());
    let positive = Jet::affine(4, 2., 0.1);
    let singular = Jet::affine(4, 0., 1.);
    assert!(positive.divide(&singular).is_err());
    assert!(singular.sqrt().is_err());
    assert!(Jet::constant(2, -1.).sqrt().is_err());
    assert!(positive.divide(&Jet::constant(2, Real::INFINITY)).is_err());
    assert!(Jet::from_coefficients(vec![0., Real::NAN]).is_err());
    assert_eq!(Jet::constant(0, -0.).multiply(&positive).order(), 4);
    let short = Jet::constant(0, -0.);
    let actual = short.multiply(&positive);
    let expected = series(&short)?
        * Series::from_coefficients(positive.active().iter().copied())
            .map_err(|error| SpiceError::circuit(error.to_string()))?;
    assert_eq!(actual.order(), positive.order());
    for (degree, &value) in actual.coefficients().iter().enumerate() {
        assert_eq!(value.to_bits(), expected.coefficient(degree).to_bits());
    }
    // Explicit zeros are different from absent padding: negative scalar
    // multiplication retains their IEEE sign.
    let explicit = Jet::from_coefficients(positive.coefficients().to_vec())?;
    identical(
        &short.multiply(&explicit),
        &(series(&short)? * series(&explicit)?),
    );
    Ok(())
}

#[test]
fn saturated_tangent_keeps_the_physical_partial_germ() -> SpiceResult<()> {
    for primal in [-373., -350., -20., 20., 350., 373.] {
        let input = Jet::affine(4, primal, 1.);
        let value = input.tanh();
        let slope = input.tanh_slope(&value)?;
        let exponent = -2. * primal.abs();
        let expected = if exponent.exp() >= Real::MIN_POSITIVE {
            4. * exponent.exp()
        } else {
            2_f64.mul_add(std::f64::consts::LN_2, exponent).exp()
        };
        let expected = expected / (1. + exponent.exp()).powi(2);
        assert!(expected > 0.);
        assert_eq!(slope.value().to_bits(), expected.to_bits());
        assert_eq!(value.coefficients()[1].to_bits(), expected.to_bits());
        let next = -2. * value.value() * expected;
        assert_eq!(slope.coefficients()[1].to_bits(), next.to_bits());
        identical(&value, &series(&input)?.tanh());
    }
    Ok(())
}

#[test]
fn fused_value_and_sparse_partial_ownership_are_independent() -> SpiceResult<()> {
    type D = Differential<3>;
    let x = D::variable(0, Jet::affine(8, 2., 0.25))?;
    let y = D::variable(1, Jet::affine(8, 3., -0.5))?;
    let z = D::variable(0, Jet::affine(8, 4., 0.125))?;
    let result = x.clone().mul_add(&y, &z);
    identical(
        &result.value,
        &series(&x.value)?.mul_add(series(&y.value)?, series(&z.value)?),
    );
    let [Some(dx), Some(dy), None] = result.gradient else {
        return Err(SpiceError::circuit("unexpected sparse fused partials"));
    };
    identical(&dx, &series(&y.value)?.offset(1.));
    identical(&dy, &series(&x.value)?);
    let result = x.midpoint(&y);
    let [Some(dx), Some(dy), None] = result.gradient else {
        return Err(SpiceError::circuit("unexpected sparse midpoint partials"));
    };
    assert_eq!(dx.value().to_bits(), 0.5_f64.to_bits());
    assert_eq!(dy.value().to_bits(), 0.5_f64.to_bits());
    Ok(())
}

#[test]
fn known_short_polynomials_keep_requested_order_without_evaluating_padding() -> SpiceResult<()> {
    for order in 2..=MAX_ORDER {
        let scalar = Jet::constant(order, -2.);
        let affine = Jet::affine(order, 3., 0.25);
        assert_eq!(scalar.active().len(), 1);
        assert_eq!(affine.active().len(), 2);
        let product = scalar.multiply(&affine);
        assert_eq!(product.order(), order);
        assert_eq!(product.active().len(), 2);
        assert_eq!(product.active(), &[-6., -0.5]);
        assert!(
            product.coefficients()[2..]
                .iter()
                .all(|&x| x.to_bits() == 0)
        );
        let square = affine.multiply(&affine);
        assert_eq!(square.active(), &[9., 1.5, 0.0625]);
        let quotient = affine.divide(&scalar)?;
        assert_eq!(quotient.active(), &[-1.5, -0.125]);
        let sum = scalar.clone().add(&affine);
        assert_eq!(sum.active(), &[1., 0.25]);
        let reciprocal = affine.reciprocal()?;
        assert_eq!(reciprocal.active().len(), order + 1);
        let constant_exp = scalar.exp();
        assert_eq!(constant_exp.active().len(), 1);
        assert_eq!(constant_exp.order(), order);
        // Padding is absent, while explicitly supplied zero is an operand.
        let padding = scalar.scale(Real::INFINITY);
        assert_eq!(padding.coefficients()[1].to_bits(), 0);
        let explicit = Jet::from_coefficients(vec![-2., 0.])?.scale(Real::INFINITY);
        assert!(explicit.coefficients()[1].is_nan());
    }
    let base = Jet::affine(1, 2., 0.25);
    let exponent = Jet::constant(8, -1.);
    let result = base.power(&exponent)?;
    assert_eq!(result.order(), 8);
    let full = Jet::affine(8, 2., 0.25).reciprocal()?;
    assert_eq!(result.coefficients(), full.coefficients());
    Ok(())
}

#[test]
fn unequal_order_sparse_partials_follow_requested_value_order() -> SpiceResult<()> {
    type D = Differential<3>;
    let a = D::variable(0, Jet::affine(1, 2., 0.25))?;
    let b = D::variable(1, Jet::affine(8, 3., -0.5))?;
    let c = D::variable(0, Jet::affine(2, 1., 0.125))?;
    for result in [
        a.clone().add(&b),
        a.clone().midpoint(&b),
        a.clone().multiply(&b),
        a.clone().divide(&b)?,
        a.mul_add(&b, &c),
    ] {
        assert_eq!(result.value.order(), 8);
        let [Some(dx), Some(dy), None] = result.gradient else {
            return Err(SpiceError::circuit("unexpected sparse partial ownership"));
        };
        assert_eq!(dx.order(), 8);
        assert_eq!(dy.order(), 8);
    }
    Ok(())
}

#[test]
fn short_affine_trigonometric_recurrences_retain_all_requested_degrees() {
    for order in 0..=MAX_ORDER {
        let primal = 0.375_f64;
        let rate = -0.75_f64;
        let input = Jet::affine(order, primal, rate);
        let circular = input.sin_cos();
        let hyperbolic_pair = input.sinh_cosh();
        let (sin0, cos0) = primal.sin_cos();
        let (sh0, ch0) = (primal.sinh(), primal.cosh());
        let mut factor = 1.;
        for (k, degree) in (0..=order).zip(0_u32..) {
            if degree != 0 {
                factor *= rate / f64::from(degree);
            }
            let trig = [(sin0, cos0), (cos0, -sin0), (-sin0, -cos0), (-cos0, sin0)][k % 4];
            let hyperbolic = if k.is_multiple_of(2) {
                (sh0, ch0)
            } else {
                (ch0, sh0)
            };
            for (jet, expected) in [
                (&circular.0, trig.0),
                (&circular.1, trig.1),
                (&hyperbolic_pair.0, hyperbolic.0),
                (&hyperbolic_pair.1, hyperbolic.1),
            ] {
                let expected = expected * factor;
                let actual = jet.coefficients()[k];
                assert!(
                    (actual - expected).abs() <= 4e-14 * expected.abs(),
                    "order {order} degree {degree}: {actual:e} != {expected:e}"
                );
            }
        }
    }
}

#[test]
fn unequal_order_variable_power_expands_base_before_logarithm() -> SpiceResult<()> {
    let short = Jet::affine(1, 2., 0.25);
    let full = Jet::affine(8, 2., 0.25);
    for exponent in [
        Jet::constant(8, 3.),
        Jet::constant(8, -2.),
        Jet::affine(8, 1.5, 0.125),
    ] {
        let actual = short.power(&exponent)?;
        let expected = full.power(&exponent)?;
        assert_eq!(actual.order(), 8);
        for (&a, &b) in actual.coefficients().iter().zip(expected.coefficients()) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
    }
    Ok(())
}

#[test]
fn higher_order_addend_computes_product_partials_instead_of_padding() -> SpiceResult<()> {
    type D = Differential<3>;
    let x = D::variable(0, Jet::affine(1, 2., 0.25))?;
    let y = D::variable(1, Jet::affine(1, 3., 0.5))?;
    let first = x.clone().multiply(&y);
    let result = first.mul_add(&x, &D::constant(4, 1.));
    assert_eq!(result.value.coefficients(), &[13., 5., 0.4375, 0., 0.]);
    let [Some(dx), Some(dy), None] = result.gradient else {
        return Err(SpiceError::circuit("unexpected sparse fused partials"));
    };
    // Partial products have nonzero quadratic terms even when the
    // original value and partial germs were requested only through order 1.
    assert_eq!(dx.coefficients(), &[12., 3.5, 0.125, 0., 0.]);
    assert_eq!(dy.coefficients(), &[4., 1., 0.0625, 0., 0.]);
    Ok(())
}

#[test]
fn chain_rule_uses_the_requested_order_of_the_complete_law() -> SpiceResult<()> {
    type D = Differential<3>;
    let input = Jet::affine(1, 2., 0.25);
    let slope = Jet::affine(4, 3., 0.5);
    let value = input.compose_derivative(1., &slope);
    assert_eq!(value.coefficients(), &[1., 0.75, 0.0625, 0., 0.]);
    let x = D::variable(0, Jet::affine(1, 2., 0.25))?;
    let y = D::variable(1, Jet::affine(1, 3., 0.5))?;
    let input = x.multiply(&y);
    let slope = D::variable(2, Jet::affine(1, 4., 0.5))?;
    let result = D::constant(4, 7.).with_partials([&input], [&slope]);
    assert_eq!(result.value.coefficients(), &[7., 7., 0.4375, 0., 0.]);
    let [Some(dx), Some(dy), None] = result.gradient else {
        return Err(SpiceError::circuit("unexpected lifted partials"));
    };
    assert_eq!(dx.coefficients(), &[12., 3.5, 0.25, 0., 0.]);
    assert_eq!(dy.coefficients(), &[8., 2., 0.125, 0., 0.]);
    Ok(())
}

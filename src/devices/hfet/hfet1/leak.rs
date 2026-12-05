//! HFET1's two-exponential leakage approximation, shared by the scalar
//! reference load and the exact physical germ.
use super::{Derived, Hfet1};
use crate::devices::mos::arithmetic::Value;
use crate::maths::taylor::{Jet, differential::Differential};
use crate::primitives::{Real, SpiceError, SpiceResult};
use std::cmp::Ordering::{self, Greater};

const U0: Real = -2.303;

#[derive(Clone, Copy)]
struct Approximation {
    saturation: Real,
    thermal: Real,
    resistance: Real,
    upper: bool,
}

impl Approximation {
    fn argument<T: Value>(self, voltage: &T) -> T {
        voltage
            .constant(self.saturation)
            .scaled_add(self.resistance, voltage)
            .divided_by(self.thermal)
            .offset((self.resistance * self.saturation / self.thermal).ln())
    }

    fn current<T: Value>(self, voltage: &T) -> Result<T, T::Error> {
        if self.resistance == 0. {
            return Ok(voltage
                .divided_by(self.thermal)
                .exponential_current(self.saturation)
                .0);
        }
        let current = diode(&self.argument(voltage), self.upper)?;
        Ok(current
            .scaled(self.thermal)
            .divided_by(self.resistance)
            .offset(-self.saturation))
    }
}

/// The reference approximation to the solution of I + ln(I) = u.
fn diode<T: Value>(u: &T, upper: bool) -> Result<T, T::Error> {
    const A: Real = 2.221;
    const B: Real = 6.804;
    const C: Real = 1.685;
    let it = if upper {
        let b = u.offset(-U0).scaled(0.5);
        let norm = b.times(&b).offset(0.25 * C * C).root()?;
        u.offset(-U0)
            .divided_by(-B)
            .exponential()
            .scaled_add(A, u)
            .minus(&b.plus(&norm).logarithm()?)
    } else {
        let expu = u.exponential();
        expu.times(&expu.scaled(-1.).offset(1.))
    };
    let ut = it.plus(&it.logarithm()?);
    let b = u.minus(&ut);
    let c = it.offset(1.);
    let correction = b.ratio(&c)?;
    let quadratic = b.scaled(0.5).times(&b).ratio(&c)?.ratio(&c)?.ratio(&c)?;
    Ok(it.times(&correction.offset(1.).plus(&quadratic)))
}

/// A pair of laws evaluated in either the physical coordinates or an
/// independent local voltage coordinate. Both use the same selected branches.
pub(super) trait CurrentPair {
    fn evaluate<T: Value>(&self, voltage: &T) -> Result<[T; 2], T::Error>;
}

impl CurrentPair for [Approximation; 2] {
    fn evaluate<T: Value>(&self, voltage: &T) -> Result<[T; 2], T::Error> {
        Ok([self[0].current(voltage)?, self[1].current(voltage)?])
    }
}

/// If I(0)=0, the Taylor coefficient of I(x)/x at degree n is
/// I'(x)[n]/(n+1). The independent local derivative supplies the final
/// coefficient without requesting order `MAX_ORDER + 1` from the shared kernels.
fn factor_common_zero(current: &Differential<1>) -> SpiceResult<Jet> {
    let order = current.value.order();
    let Some(derivative) = &current.gradient[0] else {
        return Ok(Jet::constant(order, 0.));
    };
    let mut degree = 0.;
    Jet::from_coefficients(derivative.coefficients().iter().map(|coefficient| {
        degree += 1.;
        coefficient / degree
    }))
}

/// The C scalar midpoint at an exact zero is an isolated convention. The
/// physical germ instead follows the regular limit of the harmonic sum.
/// At a shared zero factor the local voltage before dividing the series.
pub(super) trait LeakValue: Value {
    fn harmonic_current(
        &self,
        pair: &[Self; 2],
        evaluate: &impl CurrentPair,
    ) -> Result<Self, Self::Error>;
}

impl LeakValue for Real {
    fn harmonic_current(
        &self,
        [a, b]: &[Self; 2],
        _evaluate: &impl CurrentPair,
    ) -> Result<Self, Self::Error> {
        Ok(if a * b == 0. {
            Self::midpoint(*a, *b)
        } else {
            1. / (1. / a + 1. / b)
        })
    }
}

impl<const N: usize> LeakValue for Differential<N> {
    fn harmonic_current(
        &self,
        [a, b]: &[Self; 2],
        evaluate: &impl CurrentPair,
    ) -> SpiceResult<Self> {
        let scale = a.point().abs().max(b.point().abs());
        if scale != 0. {
            let lhs = a.divided_by(scale);
            let rhs = b.divided_by(scale);
            return a.times(&rhs).ratio(&lhs.plus(&rhs));
        }
        let order = self.value.order();
        let voltage = Differential::<1>::variable(0, Jet::affine(order, self.point(), 1.))?;
        let [a, b] = evaluate.evaluate(&voltage)?;
        let a = factor_common_zero(&a)?;
        let b = factor_common_zero(&b)?;
        let scale = a.value().abs().max(b.value().abs());
        if scale == 0. {
            return Err(SpiceError::circuit(
                "singular HFET1 leakage approximation at shared root",
            ));
        }
        let lhs = a.clone().scale(scale.recip());
        let rhs = b.scale(scale.recip());
        let quotient = a.multiply(&rhs).divide(&lhs.add(&rhs))?;
        let displacement = self.value.clone().with_value(0.);
        let mut slope = Jet::constant(order, 0.);
        let mut degree =
            Real::from(u32::try_from(order + 1).map_err(|_| {
                SpiceError::circuit("HFET1 leakage Taylor order exceeds precision")
            })?);
        for &coefficient in quotient.coefficients().iter().rev() {
            slope = slope.multiply(&displacement).offset(degree * coefficient);
            degree -= 1.;
        }
        let value = self.value.compose_derivative(0., &slope);
        value.check()?;
        Ok(self.clone().lift(value, &slope))
    }
}

#[derive(Clone, Copy)]
struct Junction {
    resistance: Real,
    saturation: [Real; 2],
    emission: [Real; 2],
}

impl Junction {
    fn current<T: LeakValue>(
        self,
        voltage: &T,
        vt: Real,
        gmin: Real,
        guard_slot: usize,
        guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<(T, Real), T::Error> {
        let [is1, is2] = self.saturation;
        if is1 == 0. || is2 == 0. {
            return Ok((voltage.constant(0.), 0.));
        }
        let [m1, m2] = self.emission;
        let (vt1, vt2) = (vt * m1, vt * m2);
        if !guard(guard_slot, voltage, -10. * vt1, Greater)? {
            return Ok((voltage.scaled_add(gmin, &voltage.constant(-is1)), gmin));
        }
        let vteff = vt1 + vt2;
        let iseff = is2 * (is1 / is2).powf(m1 / (m1 + m2));
        let rs = self.resistance;
        let mut approximations = [
            Approximation {
                saturation: is1,
                thermal: vt1,
                resistance: rs,
                upper: false,
            },
            Approximation {
                saturation: iseff,
                thermal: vteff,
                resistance: rs,
                upper: false,
            },
        ];
        if rs > 0. {
            for (index, approximation) in approximations.iter_mut().enumerate() {
                approximation.upper = guard(
                    guard_slot + 1 + index,
                    &approximation.argument(voltage),
                    U0,
                    Greater,
                )?;
            }
        }
        let pair = approximations.evaluate(voltage)?;
        let approximate = voltage.harmonic_current(&pair, &approximations)?;
        let dvdi0 = voltage
            .constant(rs)
            .plus(&voltage.constant(vt1).ratio(&approximate.offset(is1))?)
            .plus(&voltage.constant(vt2).ratio(&approximate.offset(is2))?);
        let v0 = approximate.scaled(rs).plus(
            &approximate
                .divided_by(is2)
                .logarithm_one_plus()?
                .scaled_add(
                    vt2,
                    &approximate
                        .divided_by(is1)
                        .logarithm_one_plus()?
                        .scaled(vt1),
                ),
        );
        let current = approximate.plus(&voltage.minus(&v0).ratio(&dvdi0)?);
        let current = if guard(guard_slot + 3, &current, -is1, Greater)? {
            current
        } else {
            voltage.constant(-is1)
        }
        .scaled(0.99999);
        let slope = 1. / (rs + vt1 / (current.point() + is1) + vt2 / (current.point() + is2));
        Ok((current, slope))
    }
}

impl Hfet1 {
    pub(super) fn gate_leak_law<T: LeakValue>(
        &self,
        derived: &Derived,
        [vgs, vgd]: [&T; 2],
        gmin: Real,
        mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<[(T, Real); 2], T::Error> {
        let model = &self.model;
        if model.gatemod != 0. {
            return Ok([(vgs.constant(0.), 0.), (vgd.constant(0.), 0.)]);
        }
        let vt = derived.channel.vt;
        let junctions = [
            Junction {
                resistance: model.rgs,
                saturation: [derived.is1s, derived.is2s],
                emission: [model.m1s, model.m2s],
            },
            Junction {
                resistance: model.rgd,
                saturation: [derived.is1d, derived.is2d],
                emission: [model.m1d, model.m2d],
            },
        ];
        let mut result = [(vgs.constant(0.), 0.), (vgd.constant(0.), 0.)];
        for (index, ((output, voltage), junction)) in
            result.iter_mut().zip([vgs, vgd]).zip(junctions).enumerate()
        {
            let (current, slope) =
                junction.current(voltage, vt, gmin, 8 + 4 * index, &mut guard)?;
            let argument = voltage.scaled(-model.del).divided_by(vt);
            let leakage = argument.scaled_exponential(derived.ggrwl);
            *output = (
                voltage.product_add(&leakage, &current),
                leakage.point().mul_add(1. - argument.point(), slope),
            );
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn common_root_leakage_preserves_all_local_partials() -> SpiceResult<()> {
        type D = Differential<1>;
        struct PolynomialPair;
        impl CurrentPair for PolynomialPair {
            fn evaluate<T: Value>(&self, voltage: &T) -> Result<[T; 2], T::Error> {
                Ok([
                    voltage.times(&voltage.offset(2.)),
                    voltage.times(&voltage.scaled(-0.5).offset(3.)),
                ])
            }
        }
        let evaluate = PolynomialPair;
        for time_slope in [0., 0.2, -0.2] {
            let v = D::variable(0, Jet::affine(64, 0., time_slope))?;
            let actual = v.harmonic_current(&evaluate.evaluate(&v)?, &evaluate)?;
            let expected = v
                .times(&v.clone().offset(2.))
                .times(&v.scaled(-0.5).offset(3.))
                .ratio(&v.scaled(0.5).offset(5.))?;
            for (a, e) in [
                (&actual.value, &expected.value),
                (
                    actual.gradient[0].as_ref().unwrap(),
                    expected.gradient[0].as_ref().unwrap(),
                ),
            ] {
                for (av, ev) in a.coefficients().iter().zip(e.coefficients()) {
                    assert!(
                        (av - ev).abs() <= 1e-12_f64.mul_add(ev.abs(), 1e-30),
                        "{av:e} != {ev:e}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn nonlinear_common_root_retains_maximum_order_and_stationary_partials() -> SpiceResult<()> {
        use crate::maths::taylor::MAX_ORDER;
        // Two exponential currents with the same argument have harmonic
        // sum (2*3)/(2+3) * expm1(v), including its regular limit at zero.
        let pair = [
            Approximation {
                saturation: 2.,
                thermal: 1.,
                resistance: 0.,
                upper: false,
            },
            Approximation {
                saturation: 3.,
                thermal: 1.,
                resistance: 0.,
                upper: false,
            },
        ];
        for order in [0, 1, 16, MAX_ORDER] {
            for time_slope in [0., 0.2, -0.2] {
                let voltage = Differential::<1>::variable(0, Jet::affine(order, 0., time_slope))?;
                let actual = voltage.harmonic_current(&pair.evaluate(&voltage)?, &pair)?;
                let gradient = actual.gradient[0].as_ref().unwrap();
                assert_eq!(actual.value.order(), order);
                assert_eq!(gradient.order(), order);
                let mut expected = 1.2;
                for (degree, (&value, &partial)) in actual
                    .value
                    .coefficients()
                    .iter()
                    .zip(gradient.coefficients())
                    .enumerate()
                {
                    let target = if degree == 0 { 0. } else { expected };
                    assert!(
                        (value - target).abs() <= 1e-12 * target.abs() + 1e-30,
                        "value {order}/{degree}: {value:e} != {target:e}"
                    );
                    assert!(
                        (partial - expected).abs() <= 1e-12 * expected.abs() + 1e-30,
                        "partial {order}/{degree}: {partial:e} != {expected:e}"
                    );
                    let next_degree = u32::try_from(degree + 1).unwrap();
                    expected *= time_slope / f64::from(next_degree);
                }
            }
        }
        // A caller without physical partial coordinates still gets the
        // full value germ from the same independent local factorization.
        let voltage = Differential::<0>::constant(MAX_ORDER, 0.);
        let result = voltage.harmonic_current(&pair.evaluate(&voltage)?, &pair)?;
        assert!(result.value.is_zero());
        Ok(())
    }
}

//! Input-referred voltage-noise transport. The fixed, independently measured
//! linear short-circuit stage gains are test instrumentation, not a second
//! implementation of the nonlinear amplifier driver.

use super::{ONE, phase, spec};
use ngspice_rs::{
    devices::{
        ModelContext,
        code_model::{
            input_network::{
                DifferentialInputSpec, InputBufferPole, InputSpectralLoading,
                PreparedDifferentialInput,
            },
            input_noise::{InputVoltageDrive, InputVoltageNoise, WhiteFlickerNoise},
            rational::LoadedVoltageSpec,
        },
        noise::{NoiseCoordinate, NoiseKind},
    },
    primitives::{Complex, NodeId, SpiceResult},
};
use std::f64::consts::TAU;

const DESTINATION: NodeId = NodeId::new(1);
const RAILS: [NodeId; 2] = [NodeId::new(2), NodeId::new(3)];

fn source(
    material: InputVoltageNoise,
    input: &PreparedDifferentialInput,
    context: &ModelContext,
    drive: InputVoltageDrive,
) -> SpiceResult<(f64, [Complex; 3])> {
    let source = material
        .source(input, context, drive, DESTINATION)?
        .unwrap();
    assert_eq!(source.suffix, "_input_voltage");
    let NoiseKind::Generalized {
        density,
        injections,
    } = source.kind
    else {
        panic!("expected coherent voltage-noise injection");
    };
    let expected = match drive {
        InputVoltageDrive::Ground { .. } => vec![DESTINATION],
        InputVoltageDrive::Rails { rails, .. } => vec![DESTINATION, rails[0], rails[1]],
    };
    assert_eq!(injections.len(), expected.len());
    let mut weights = [Complex::ZERO; 3];
    for (((coordinate, weight), node), output) in injections.iter().zip(expected).zip(&mut weights)
    {
        assert_eq!(*coordinate, NoiseCoordinate::Node(node));
        *output = *weight;
    }
    if matches!(drive, InputVoltageDrive::Rails { .. }) {
        assert_eq!(weights[0], -(weights[1] + weights[2]));
    }
    Ok((density, weights))
}

const fn ground(tangent: f64) -> InputVoltageDrive {
    InputVoltageDrive::Ground { tangent }
}

const fn rails(tangents: [f64; 2]) -> InputVoltageDrive {
    InputVoltageDrive::Rails {
        rails: RAILS,
        tangents,
    }
}

struct Observation<'a> {
    kind: &'a str,
    sense: &'a str,
    noise: InputVoltageNoise,
    input: PreparedDifferentialInput,
    phase_active: bool,
}

impl<'a> Observation<'a> {
    fn parse(row: &[&'a str; 12]) -> SpiceResult<Self> {
        let kind = row[2];
        let phase_scale: f64 = row[9].parse().unwrap();
        let ft: f64 = row[8].parse().unwrap();
        let material = DifferentialInputSpec {
            compensation: (phase_scale > 0.).then(|| LoadedVoltageSpec {
                frequency_scale: phase_scale,
                ..phase()
            }),
            buffer: (ft > 0.).then_some(InputBufferPole {
                resistance: 1.,
                capacitance: ft,
            }),
            rail_capacitance: [[row[6].parse().unwrap(); 2]; 2],
            differential_capacitance: row[7].parse().unwrap(),
            damping_scale: 1.,
        };
        Ok(Self {
            kind,
            sense: row[3],
            noise: InputVoltageNoise {
                law: WhiteFlickerNoise::new(row[4].parse().unwrap(), row[5].parse().unwrap())?,
                loading: if kind == "MULTGMAMP" {
                    InputSpectralLoading::Unloaded
                } else {
                    InputSpectralLoading::Physical
                },
            },
            input: PreparedDifferentialInput::prepare(material)?,
            phase_active: phase_scale > 0.,
        })
    }

    fn power(&self, frequency: f64) -> SpiceResult<f64> {
        let context = ModelContext::default()
            .with_gmin(1e-8)
            .with_frequency(frequency);
        let (density, gain) = if self.kind == "MULTGMAMP" {
            let (density, [injection, ..]) =
                source(self.noise, &self.input, &context, ground(0.01))?;
            let transfer = if self.sense == "out" {
                ONE
            } else {
                Complex::ZERO
            };
            (density, injection * transfer)
        } else {
            // Fixed independently characterized RROPAMP zero differential,
            // full compliance: 100 kHz GBW, 1000 AVOL, 1k load, 10k output,
            // 100 ohm ZX and 1 pF Miller storage.
            let gm2 = 0.0089;
            let cm = 1e-12;
            let gm1 = TAU * 1e5 * cm / (100. * gm2);
            let g1 = gm1 * gm2 / (1000. * 0.0011) + 2e-11;
            let sc = Complex::imaginary(TAU * frequency * cm);
            let drive = if self.phase_active {
                rails([0.5 * gm1; 2])
            } else {
                ground(gm1)
            };
            let (density, [injection, upper, lower]) =
                source(self.noise, &self.input, &context, drive)?;
            let miller = injection / (Complex::real(g1) + sc);
            let gain = match self.sense {
                "out" => (sc - Complex::real(gm2)) * miller,
                "dd" => Complex::real(f64::midpoint(gm2, g1)) * miller + upper,
                "ss" => Complex::real(f64::midpoint(gm2, g1)) * miller + lower,
                "non" => Complex::ZERO,
                other => panic!("unexpected measured terminal {other}"),
            };
            (density, gain)
        };
        Ok(density * gain.magnitude().powi(2))
    }
}

// The reference computes tiny rail responses by cancellation. Repeating the
// identical measurement at different ideal current-to-voltage gains measures
// its resolution independently of our prediction. Keep every repeat and use
// their normalized interval, without changing the model tolerance.
type ReferenceKey = (&'static str, &'static str, &'static str);
type ReferenceInterval = (f64, f64, usize);

fn reference_intervals() -> std::collections::BTreeMap<ReferenceKey, ReferenceInterval> {
    let mut intervals = std::collections::BTreeMap::new();
    for row in include_str!("../fixtures/native-amplifier-input/input-voltage-noise-rescaled.csv")
        .lines()
        .skip(1)
    {
        let [archive, case, frequency, gain, power]: [&str; 5] =
            row.split(',').collect::<Vec<_>>().try_into().unwrap();
        let gain: f64 = gain.parse().unwrap();
        let power = power.parse::<f64>().unwrap() / gain.powi(2);
        assert!(power.is_finite() && power >= 0.);
        let entry = intervals
            .entry((archive, case, frequency))
            .or_insert((power, power, 0));
        entry.0 = entry.0.min(power);
        entry.1 = entry.1.max(power);
        entry.2 += 1;
    }
    assert_eq!(intervals.len(), 84);
    assert!(intervals.values().all(|(_, _, count)| *count == 19));
    intervals
}

#[test]
fn measured_equivalent_input_voltage_noise() -> SpiceResult<()> {
    let rows: Vec<[&str; 12]> =
        include_str!("../fixtures/native-amplifier-input/input-voltage-noise.csv")
            .lines()
            .skip(1)
            .map(|line| line.split(',').collect::<Vec<_>>().try_into().unwrap())
            .collect();
    let mut qualified = 0;
    let mut intervals = reference_intervals();
    for group in rows.chunk_by(|a, b| a[..10] == b[..10]) {
        let observation = Observation::parse(&group[0])?;
        for row in group {
            let frequency = row[10].parse().unwrap();
            let predicted = observation.power(frequency)?;
            let measured: f64 = row[11].parse().unwrap();
            let (low, high) = intervals.remove(&(row[0], row[1], row[10])).map_or(
                (measured, measured),
                |(low, high, _)| {
                    // The original unit-gain observation is also retained.
                    assert!(
                        measured >= low && measured <= high,
                        "{row:?}: repeat interval does not contain original"
                    );
                    (low, high)
                },
            );
            let lower = low - 1e-7_f64.mul_add(low.abs(), 1e-55);
            let upper = high + 1e-7_f64.mul_add(high.abs(), 1e-55);
            assert!(
                predicted >= lower && predicted <= upper,
                "{row:?}: {predicted:e} outside [{lower:e}, {upper:e}]",
            );
            qualified += 1;
        }
    }
    assert_eq!(qualified, 504);
    assert!(intervals.is_empty());
    Ok(())
}

#[test]
fn voltage_noise_generator_identity_and_loading_policy() -> SpiceResult<()> {
    let direct = PreparedDifferentialInput::prepare(spec(false, false))?;
    let buffered = PreparedDifferentialInput::prepare(spec(true, true))?;
    let white = InputVoltageNoise {
        law: WhiteFlickerNoise::new(1e-9, 0.)?,
        loading: InputSpectralLoading::Physical,
    };
    assert!(!white.depends_on_frequency(&direct));
    assert!(white.depends_on_frequency(&buffered));
    let flicker = InputVoltageNoise {
        law: WhiteFlickerNoise::new(1e-9, 1e3)?,
        ..white
    };
    assert!(flicker.depends_on_frequency(&direct));
    let absent = InputVoltageNoise {
        law: WhiteFlickerNoise::new(0., -1.)?,
        ..white
    };
    let context = ModelContext::default().with_frequency(1e6);
    assert!(!absent.depends_on_frequency(&buffered));
    assert!(
        absent
            .source(&buffered, &context, ground(1.), DESTINATION)?
            .is_none()
    );
    let (density, [gain, ..]) = source(white, &buffered, &context, ground(0.))?;
    assert_eq!(density, 1e-9_f64.powi(2));
    assert_eq!(gain, Complex::ZERO);
    let (_, [positive, ..]) = source(white, &buffered, &context, ground(2.))?;
    let (_, [negative, ..]) = source(white, &buffered, &context, ground(-2.))?;
    assert_eq!(positive, -negative);
    let (_, [command, upper, lower]) = source(white, &buffered, &context, rails([1.5, 0.5]))?;
    assert!((command - positive).magnitude() <= 1e-15 * positive.magnitude());
    assert!((upper - lower * Complex::real(3.)).magnitude() <= 1e-15 * upper.magnitude());
    let (_, zero) = source(white, &buffered, &context, rails([0.; 2]))?;
    assert_eq!(zero, [Complex::ZERO; 3]);
    assert!(
        white
            .source(&buffered, &context, rails([1., f64::INFINITY]), DESTINATION)
            .is_err()
    );

    assert!(
        white
            .source(&buffered, &context, ground(f64::NAN), DESTINATION)
            .is_err()
    );
    Ok(())
}

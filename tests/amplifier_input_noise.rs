//! Independently measured input-current spectral covariance and corner laws.
use std::path::Path;

use ngspice_rs::{
    analysis::{AnalysisContext, AnalysisInput, Plot},
    devices::{
        Circuit,
        code_model::input_noise::{InputCurrentNoise, InputCurrentNoiseSpec, WhiteFlickerNoise},
    },
    netlist::{Parser, source::parse_deck_text},
    primitives::{AnalysisKind, SpiceResult},
};

fn circuit(material: InputCurrentNoiseSpec, a: &str, b: &str, sign: &str) -> SpiceResult<Circuit> {
    let second = if b == "none" {
        format!("hmeasure sense ref v{a} 1")
    } else {
        format!("hmeasure sense middle v{a} 1\nhsecond middle ref v{b} {sign}")
    };
    let body = format!(
        "input covariance\nvnon non 0 2.6\nvinv inv 0 2.5\n\
         vdd dd 0 5\nvss ss 0 0\nvout out 0 2.5\n\
         vref ref 0 dc 0 ac 1\n{second}\n.end\n"
    );
    let deck = Parser::new().parse_deck(&parse_deck_text(Path::new("input-noise.cir"), &body))?;
    let mut c = Circuit::from_netlist(&deck)?;
    let inputs = ["non", "inv"].map(|name| c.nodes().get(name).unwrap());
    let rails = ["dd", "ss"].map(|name| c.nodes().get(name).unwrap());
    c.add_device(Box::new(InputCurrentNoise::new(
        "input_noise",
        inputs,
        rails,
        material,
    )?))?;
    c.finalize()?;
    Ok(c)
}

fn noise(c: &mut Circuit, stepping: &[&str]) -> SpiceResult<Plot> {
    let args = ["v(sense)", "vref"]
        .into_iter()
        .chain(stepping.iter().copied());
    AnalysisInput::with_arguments(AnalysisKind::Noise, args)
        .resolve()?
        .run(c, &AnalysisContext::default())
}

fn power(plot: &Plot, index: usize) -> f64 {
    plot.value("onoise_spectrum", index).unwrap().re.powi(2)
}

fn close(got: f64, expected: f64, label: impl std::fmt::Debug) {
    assert!(
        (got - expected).abs() <= 2e-10_f64.mul_add(expected.abs(), 1e-49),
        "{label:?}: {got:e} != {expected:e}",
    );
}

#[test]
fn measured_input_current_and_covariance_spectra() -> SpiceResult<()> {
    let data: Vec<_> = include_str!("fixtures/native-amplifier-input/input-current-noise.csv")
        .lines()
        .skip(1)
        .map(|row| row.split(',').collect::<Vec<_>>().try_into().unwrap())
        .collect::<Vec<[&str; 11]>>();
    for group in data.chunk_by(|a, b| a[..9] == b[..9]) {
        let [_, _, _, amplitude, corner, coefficient, a, b, sign, ..] = group[0];
        let white = WhiteFlickerNoise::new(amplitude.parse().unwrap(), corner.parse().unwrap())?;
        let spec = InputCurrentNoiseSpec {
            independent: [white; 2],
            common_frequency_coefficient: coefficient.parse().unwrap(),
        };
        let mut c = circuit(spec, a, b, sign)?;
        for row in group {
            let plot = noise(&mut c, &["lin", "1", row[9], row[9]])?;
            assert_eq!(plot.point_count(), 1);
            close(power(&plot, 0), row[10].parse().unwrap(), row);
            close(
                plot.value("inoise_spectrum", 0).unwrap().re.powi(2),
                power(&plot, 0),
                row,
            );
        }
    }
    Ok(())
}

#[test]
fn frequency_refresh_and_signed_flicker_corner() -> SpiceResult<()> {
    let material = InputCurrentNoiseSpec {
        independent: [
            WhiteFlickerNoise::new(1e-12, -10.)?,
            WhiteFlickerNoise::new(2e-12, 100.)?,
        ],
        common_frequency_coefficient: 3e-15,
    };
    let mut c = circuit(material, "non", "inv", "-1")?;
    let plot = noise(&mut c, &["dec", "5", "10", "100meg"])?;
    for index in 0..plot.point_count() {
        let f = plot.value("frequency", index).unwrap().re;
        // Common-mode injections cancel exactly in the difference.
        let expected = 4e-24_f64.mul_add(1. + 100. / f, 1e-24 * (1. - 10. / f));
        close(power(&plot, index), expected, f);
    }
    let failure = noise(&mut c, &["lin", "2", "1", "10"]).unwrap_err();
    assert!(
        failure
            .to_string()
            .contains("negative white/flicker spectral density")
    );
    let mut c = circuit(material, "non", "dd", "1")?;
    let plot = noise(&mut c, &["dec", "6", "10", "100meg"])?;
    for index in 0..plot.point_count() {
        let f = plot.value("frequency", index).unwrap().re;
        // Coherent cancellation with one rail leaves the same common PSD
        // as a single input; the two independent rail factors stay separate.
        let expected = (3e-15 * f).mul_add(3e-15 * f, 1e-24 * (1. - 10. / f));
        close(power(&plot, index), expected, f);
    }
    Ok(())
}

#[test]
fn spectral_arithmetic_retains_representable_extreme_products() -> SpiceResult<()> {
    for (amplitude, corner, f, expected) in [
        (1e-200, 1e200, 1e-200, 1.),
        (1e-100, 1e308, 1e308, 2e-200),
        (1e-12, 0., 0., 1e-24),
    ] {
        let got = WhiteFlickerNoise::new(amplitude, corner)?.density(f)?;
        assert!(
            (got / expected - 1.).abs() < 4e-15,
            "{got:e} != {expected:e}"
        );
    }
    let f = 1e308_f64;
    let corner = -f.next_down();
    let expected = (1e160_f64 / 1e8).powi(2) * ((f + corner) / f * 1e16);
    let got = WhiteFlickerNoise::new(1e160, corner)?.density(f)?;
    assert!((got / expected - 1.).abs() < 4e-15);
    assert_eq!(WhiteFlickerNoise::new(1e-12, -10.)?.density(10.)?, 0.);
    assert!(
        WhiteFlickerNoise::new(1e-12, -10.)?
            .density(10_f64.next_down())
            .is_err()
    );
    assert!(WhiteFlickerNoise::new(1e200, 0.)?.density(1.).is_err());
    assert!(WhiteFlickerNoise::new(-1., 0.).is_err());
    assert!(WhiteFlickerNoise::new(1., f64::NAN).is_err());
    assert_eq!(WhiteFlickerNoise::new(0., -10.)?.density(0.)?, 0.);
    Ok(())
}

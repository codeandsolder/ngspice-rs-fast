//! Independent C reference capture for the legacy BSIM terminal witnesses.
use std::fs;
use std::path::{Path, PathBuf};

use ngspice_conformance::ngspice::{self, Ngspice, OracleLimits, Scratch};

const DIRECTORY: &str = "tests/fixtures/legacy_bsim";
const BASE: &str = "tox=.024 vdd=5 vfb=-.9 phi=.75 k1=.75 k2=.02 n0=1.2 dl=0 dw=0 rsh=52 js=2e-5 cj=1e-3 cjsw=2e-10 pb=.74 pbsw=.83 mj=.5 mjsw=.33 cgdo=1.5e-10 cgso=2e-10 cgbo=4e-11 kf=2e-25 af=1.2";
const GEOMETRY: &str = "l=8.3u w=17.6u m=2 ad=30p as=40p pd=13u ps=17u nrd=2.3 nrs=3.1";
const REVERSED_GEOMETRY: &str = "l=8.3u w=17.6u m=2 ad=40p as=30p pd=17u ps=13u nrd=3.1 nrs=2.3";
const TIMES: [f64; 6] = [0.5e-6, 1.025e-6, 1.05e-6, 1.075e-6, 1.2e-6, 2.5e-6];
const USAGE: &str = "usage: cargo xtask legacy-bsim-fixtures [--ngspice <PATH>] [--check]";

#[derive(Clone, Copy)]
struct Model {
    level: u8,
    polarity: char,
    family: &'static str,
}

fn models() -> impl Iterator<Item = Model> {
    [
        (4, "mus=510 muz=400 eta=.02 u0=.1 u1=.06"),
        (
            5,
            "mus0=510 mu0=400 eta0=.02 ua0=.1 u10=.06 vbb=-3 ai0=.05 bi0=.5",
        ),
    ]
    .into_iter()
    .flat_map(|(level, family)| {
        ['n', 'p'].map(|polarity| Model {
            level,
            polarity,
            family,
        })
    })
}

#[derive(Clone, Copy)]
enum Orientation {
    Forward,
    Reverse,
}

impl Orientation {
    const ALL: [Self; 2] = [Self::Forward, Self::Reverse];

    const fn suffix(self) -> char {
        match self {
            Self::Forward => 'f',
            Self::Reverse => 'r',
        }
    }
}

#[derive(Clone, Copy)]
struct Witness {
    model: Model,
    orientation: Orientation,
}

impl Witness {
    fn label(self) -> String {
        format!(
            "{}{}{}",
            self.model.level,
            self.model.polarity,
            self.orientation.suffix()
        )
    }

    const fn bias(self) -> (f64, f64, f64, f64) {
        let sign = if self.model.polarity == 'n' { 1. } else { -1. };
        let (d, g, b) = match self.orientation {
            Orientation::Forward => (0.8, 2., -0.2),
            Orientation::Reverse => (-0.6, 1.5, -1.),
        };
        (sign * d, sign * g, sign * b, sign)
    }

    fn circuit(self, name: &str, equivalent: bool, transient: bool) -> [String; 4] {
        let label = self.label();
        let (d, g, b, sign) = self.bias();
        let initial = sign.mul_add(-0.5, g);
        let gate = if transient {
            format!("PWL(0 {initial} 1u {initial} 1.1u {g} 3u {g})")
        } else {
            format!("{g} ac 1")
        };
        let mos = if equivalent && matches!(self.orientation, Orientation::Reverse) {
            format!("m{label} 0 g{label} d{label} b{label} {name}rev {REVERSED_GEOMETRY}")
        } else {
            format!("m{label} d{label} g{label} 0 b{label} {name} {GEOMETRY}")
        };
        [
            format!("vd{label} d{label} 0 {d}"),
            format!("vg{label} g{label} 0 {gate}"),
            format!("vb{label} b{label} 0 {b}"),
            mos,
        ]
    }
}

impl Model {
    fn card(self, name: &str, parameters: &str) -> String {
        format!(
            ".model {name} {}mos(level={} {parameters} {})",
            self.polarity, self.level, self.family
        )
    }
}

fn deck(equivalent: bool, transient: bool) -> (String, Vec<String>) {
    let mut lines =
        vec!["Independent legacy BSIM1/2 physical terminal-current witnesses".to_owned()];
    let mut names = Vec::new();
    for model in models() {
        let name = format!("mod{}{}", model.level, model.polarity);
        lines.push(model.card(&name, BASE));
        if equivalent {
            let swapped = BASE.replace("cgdo=1.5e-10 cgso=2e-10", "cgdo=2e-10 cgso=1.5e-10");
            lines.push(model.card(&format!("{name}rev"), &swapped));
        }
        for orientation in Orientation::ALL {
            let witness = Witness { model, orientation };
            lines.extend(witness.circuit(&name, equivalent, transient));
            let label = witness.label();
            names.extend(['d', 'g', 'b'].map(|terminal| format!("i(v{terminal}{label})")));
        }
    }
    lines.extend([
        ".options gmin=1e-15 reltol=1e-9 abstol=1e-13 vntol=1e-9".to_owned(),
        ".end\n".to_owned(),
    ]);
    (lines.join("\n"), names)
}

fn scalar(text: &str) -> Result<f64, String> {
    let value = text
        .trim()
        .parse::<f64>()
        .map_err(|error| format!("invalid reference scalar {text:?}: {error}"))?;
    if !value.is_finite() {
        return Err(format!("nonfinite reference scalar {text:?}"));
    }
    Ok(value)
}

// The witness format uses a signed, at least two-digit decimal exponent.
fn scientific(value: f64) -> Result<String, String> {
    let text = format!("{value:.17e}");
    let (mantissa, exponent) = text
        .split_once('e')
        .ok_or_else(|| format!("nonfinite reference value {value}"))?;
    let exponent = exponent.parse::<i32>().map_err(|error| error.to_string())?;
    Ok(format!("{mantissa}e{exponent:+03}"))
}

fn printed<'a>(log: &'a str, name: &str, count: usize) -> Result<Vec<&'a str>, String> {
    let values: Vec<_> = log
        .lines()
        .filter_map(|line| {
            let (key, value) = line.split_once('=')?;
            (key.trim() == name).then_some(value.trim())
        })
        .collect();
    if values.len() != count {
        return Err(format!(
            "expected {count} values for {name}, got {}\n{log}",
            values.len()
        ));
    }
    Ok(values)
}

fn run(oracle: &Ngspice, scratch: &Scratch, text: &str) -> Result<String, String> {
    let path = scratch.path().join("witness.cir");
    fs::write(&path, text).map_err(|error| format!("{}: {error}", path.display()))?;
    let output = oracle.run(
        scratch.path(),
        &[std::ffi::OsStr::new("-b"), path.as_os_str()],
    )?;
    output.require_success("legacy BSIM oracle")?;
    Ok(output.transcript())
}

fn control(deck: &str, commands: &str) -> Result<String, String> {
    let base = deck
        .strip_suffix(".end\n")
        .ok_or("witness deck lacks .end")?;
    Ok(format!("{base}.control\n{commands}quit\n.endc\n.end\n"))
}

fn dc_ac(oracle: &Ngspice, deck: &str, names: &[String]) -> Result<String, String> {
    let scratch = Scratch::new("legacy-bsim-dc-ac")?;
    let names_list = names.join(" ");
    let text = control(
        deck,
        &format!("set numdgt=17\nop\nprint {names_list}\nac lin 1 1meg 1meg\nprint {names_list}\n"),
    )?;
    let log = run(oracle, &scratch, &text)?;
    let mut rows = vec!["# ngspice 47 KLU: source, DC A, AC real A, AC imag A".to_owned()];
    for name in names {
        let values = printed(&log, name, 2)?;
        let (real, imag) = values[1]
            .split_once(',')
            .ok_or_else(|| format!("expected complex AC value for {name}"))?;
        rows.push(format!(
            "{name}\t{}\t{}\t{}",
            scientific(scalar(values[0])?)?,
            scientific(scalar(real)?)?,
            scientific(scalar(imag)?)?
        ));
    }
    Ok(rows.join("\n") + "\n")
}

fn samples(text: &str, width: usize) -> Result<Vec<Vec<f64>>, String> {
    if width == 0 {
        return Err("transient samples require a time column".to_owned());
    }
    let mut rows = Vec::new();
    for line in text.lines() {
        let row: Vec<_> = line
            .split_whitespace()
            .map(scalar)
            .collect::<Result<_, _>>()?;
        if row.len() != width {
            return Err(format!(
                "expected {width} transient columns, got {}",
                row.len()
            ));
        }
        rows.push(row);
    }
    if rows.len() < 2 || rows.windows(2).any(|pair| pair[0][0] > pair[1][0]) {
        return Err("invalid transient sample axis".to_owned());
    }
    Ok(rows)
}

fn transient_rows(data: &[Vec<f64>], names: &[String]) -> Result<String, String> {
    let mut rows = vec!["# ngspice 47 KLU: time s, source, current A".to_owned()];
    for time in TIMES {
        let index = data.partition_point(|row| row[0] < time);
        if index == 0 || index == data.len() {
            return Err(format!("reference does not bracket {time:e}"));
        }
        let (left, right) = (&data[index - 1], &data[index]);
        let fraction = (time - left[0]) / (right[0] - left[0]);
        for (column, name) in names.iter().enumerate() {
            // Preserve separate rounding of the measured interpolation product.
            let delta = fraction * (right[column + 1] - left[column + 1]);
            let current = left[column + 1] + delta;
            rows.push(format!(
                "{}\t{name}\t{}",
                scientific(time)?,
                scientific(current)?
            ));
        }
    }
    Ok(rows.join("\n") + "\n")
}

fn transient(oracle: &Ngspice, deck: &str, names: &[String]) -> Result<String, String> {
    let scratch = Scratch::new("legacy-bsim-transient")?;
    let text = control(
        deck,
        &format!(
            "set wr_singlescale\nset numdgt=17\ntran 0.5n 3u 0 0.5n\nwrdata currents.dat {}\n",
            names.join(" ")
        ),
    )?;
    run(oracle, &scratch, &text)?;
    let path = scratch.path().join("currents.dat");
    let data = fs::read_to_string(&path).map_err(|error| format!("{}: {error}", path.display()))?;
    transient_rows(&samples(&data, names.len() + 1)?, names)
}

fn noise_witness(oracle: &Ngspice, witness: Witness) -> Result<String, String> {
    let (d, g, b, _) = witness.bias();
    let model = witness.model;
    // Use independent DC currents with no series resistance, rather than the
    // reference's cached gm/noise state slot. Each circuit has its own bias.
    let card = model.card("mm", &BASE.replace("rsh=52", "rsh=0"));
    let deck = format!(
        "noise physical witness\nvd d 0 {d}\nvg g 0 {g}\nvb b 0 {b}\nm1 d g 0 b mm {GEOMETRY}\n{card}\n.options gmin=1e-15 reltol=1e-10 abstol=1e-15 vntol=1e-11\n.end\n"
    );
    let mut commands = String::from("set numdgt=17\n");
    for voltage in [g, g - 1e-5, g + 1e-5] {
        use std::fmt::Write as _;
        writeln!(
            commands,
            "alter vg {}\nop\nprint i(vd)",
            scientific(voltage)?
        )
        .map_err(|error| error.to_string())?;
    }
    let scratch = Scratch::new("legacy-bsim-noise")?;
    let log = run(oracle, &scratch, &control(&deck, &commands)?)?;
    let values = printed(&log, "i(vd)", 3)?;
    let current = -scalar(values[0])?;
    let slope = -(scalar(values[2])? - scalar(values[1])?) / 2e-5;
    Ok(format!(
        "{}\t{}\t{}\t{}\t{}",
        model.level,
        model.polarity,
        witness.orientation.suffix(),
        scientific(current)?,
        scientific(slope)?
    ))
}

fn noise(oracle: &Ngspice) -> Result<String, String> {
    let mut rows =
        vec!["# ngspice 47 KLU: level, polarity, orientation, drain A, dId/dVg S".to_owned()];
    for model in models() {
        for orientation in Orientation::ALL {
            rows.push(noise_witness(oracle, Witness { model, orientation })?);
        }
    }
    Ok(rows.join("\n") + "\n")
}

fn capture(oracle: &Ngspice) -> Result<Vec<(&'static str, String)>, String> {
    let (direct, direct_names) = deck(false, false);
    let (equivalent, equivalent_names) = deck(true, false);
    let (tran, _) = deck(false, true);
    let (tran_equivalent, tran_names) = deck(true, true);
    Ok(vec![
        ("dc-ac.tsv", dc_ac(oracle, &direct, &direct_names)?),
        (
            "dc-ac-forward-equivalent.tsv",
            dc_ac(oracle, &equivalent, &equivalent_names)?,
        ),
        (
            "tran-forward-equivalent.tsv",
            transient(oracle, &tran_equivalent, &tran_names)?,
        ),
        ("noise-dc.tsv", noise(oracle)?),
        ("dc-ac.cir", direct),
        ("dc-ac-forward-equivalent.cir", equivalent),
        ("tran.cir", tran),
        ("tran-forward-equivalent.cir", tran_equivalent),
    ])
}

fn reference(root: &Path, path: Option<&Path>) -> Result<Ngspice, String> {
    let oracle = ngspice::locate(path, root, OracleLimits::default())?;
    let scratch = Scratch::new("legacy-bsim-version")?;
    let banner = oracle.run(scratch.path(), &["--version"])?;
    banner.require_success("ngspice version")?;
    if oracle.version != "ngspice-47" || !banner.transcript().contains("KLU Direct Linear Solver") {
        return Err(format!(
            "legacy BSIM fixtures require ngspice 47 with KLU, got {}\n{}",
            oracle.version,
            banner.transcript()
        ));
    }
    Ok(oracle)
}

pub(super) fn main(root: &Path, args: &[String]) -> Result<(), String> {
    let mut args = args.iter();
    let mut path = None;
    let mut check = false;
    while let Some(argument) = args.next() {
        match argument.as_str() {
            "--ngspice" if path.is_none() => path = Some(PathBuf::from(args.next().ok_or(USAGE)?)),
            "--check" if !check => check = true,
            _ => return Err(USAGE.to_owned()),
        }
    }
    let oracle = reference(root, path.as_deref())?;
    let files = capture(&oracle)?;
    for (name, text) in files {
        super::ifparm::emit(root, &format!("{DIRECTORY}/{name}"), &text, check)?;
    }
    if check {
        println!("all eight legacy BSIM circuit and numerical witnesses reproduce exactly");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn generated_decks_reproduce_committed_sources() {
        for (equivalent, transient, expected) in [
            (
                false,
                false,
                include_str!("../../../tests/fixtures/legacy_bsim/dc-ac.cir"),
            ),
            (
                true,
                false,
                include_str!("../../../tests/fixtures/legacy_bsim/dc-ac-forward-equivalent.cir"),
            ),
            (
                false,
                true,
                include_str!("../../../tests/fixtures/legacy_bsim/tran.cir"),
            ),
            (
                true,
                true,
                include_str!("../../../tests/fixtures/legacy_bsim/tran-forward-equivalent.cir"),
            ),
        ] {
            let (source, names) = deck(equivalent, transient);
            assert_eq!(source, expected);
            assert_eq!(names.len(), 24);
        }
    }

    #[test]
    fn reference_parser_requires_finite_complete_data() {
        assert_eq!(scientific(-0.).unwrap(), "-0.00000000000000000e+00");
        assert_eq!(scientific(1e-7).unwrap(), "9.99999999999999955e-08");
        assert!(scalar("nan").is_err());
        assert!(printed("i(vd) = 2", "i(vd)", 2).is_err());
        assert_eq!(
            printed("i(vd) = 2\ni(vd) = 3", "i(vd)", 2).unwrap(),
            ["2", "3"]
        );
        assert!(samples("1 2\n0 3", 2).is_err());
        assert!(samples("0 2\n1", 2).is_err());
        assert!(samples("0 2\n1 inf", 2).is_err());
        let data = samples("0 0\n1e-6 2\n3e-6 6", 2).unwrap();
        let table = transient_rows(&data, &["i(vd)".to_owned()]).unwrap();
        assert_eq!(table.lines().count(), 7);
        assert!(
            transient_rows(&samples("0 0\n1e-7 2", 2).unwrap(), &["i(vd)".to_owned()]).is_err()
        );
    }
}

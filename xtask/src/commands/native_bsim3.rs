//! Independent ngspice 47 witnesses for the four native BSIM3 v3.2 revisions.

use super::reference_table::{Samples, numeric_rows, printed, scalar};
use ngspice_conformance::ngspice::{self, Ngspice, OracleLimits, Scratch};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Duration;

const DIRECTORY: &str = "tests/fixtures/native_bsim3v32";
const USAGE: &str =
    "usage: cargo xtask native-bsim3-fixtures [--ngspice <PATH>] [--check | --capture]";
const REVISIONS: [&str; 4] = ["3.2", "3.2.2", "3.2.3", "3.2.4"];
const TIMES: [f64; 8] = [
    0.25e-9, 0.5e-9, 0.75e-9, 1e-9, 1.25e-9, 1.5e-9, 1.75e-9, 2e-9,
];
const CIRCUIT_HEADER: &str = "# native ngspice 47, common-source with series primes, complex gain and noise amplitudes\n# version sign nqs capmod noimod voltage drain_current gm gds capbd ac1_real ac1_imag ac2_real ac2_imag ac3_real ac3_imag noise1 noise2 noise3\n";
const TRANSIENT_HEADER: &str = "# native ngspice 47 loaded circuit transient, Gear/trapezoid defaults\n# version sign nqs capmod direction time v(d) v(m1#drain) v(m1#source) i(vd) i(vg) i(vs) i(vb) [v(m1#charge)]\n";
const LIFECYCLE_HEADER: &str = "# native ngspice 47: repeated OP, hot repeats, DC temperature sweep, reset\n# revision op_index explicit_L omitted_L explicit_Cbd omitted_Cbd\n";
const MIXED_HEADER: &str = "# native ngspice 47: mixed density presence, nominal changes, temp sweep, reset\n# revision given_mask explicit_tnom op_index explicit_L omitted_L explicit_Cbd omitted_Cbd\n";

#[derive(Clone, Copy)]
struct Model {
    revision: &'static str,
    sign: i8,
    nqs: u8,
    capmod: u8,
}

fn models() -> impl Iterator<Item = Model> {
    REVISIONS.into_iter().flat_map(|revision| {
        [1, -1].into_iter().flat_map(move |sign| {
            (0..=1).flat_map(move |nqs| {
                (0..=3).map(move |capmod| Model {
                    revision,
                    sign,
                    nqs,
                    capmod,
                })
            })
        })
    })
}

impl Model {
    fn key(self, selector: i8) -> String {
        format!(
            "{} {} {} {} {selector}",
            self.revision, self.sign, self.nqs, self.capmod
        )
    }

    fn deck(self, noimod: i8, direction: Option<i8>) -> String {
        let sign = f64::from(self.sign);
        let supply = if direction == Some(-1) { -0.8 } else { 1.8 } * sign;
        let bulk = match direction {
            None => -0.25,
            Some(1) => -0.3,
            Some(_) => -1.1,
        } * sign;
        let gate = direction.map_or_else(
            || format!("dc {} ac 1", 1.5 * sign),
            |_| format!("sin({} {} 500meg)", 1.5 * sign, 0.3 * sign),
        );
        let polarity = if self.sign == 1 { "nmos" } else { "pmos" };
        let tolerances = if direction.is_some() {
            "reltol=1e-6 abstol=1e-12 vntol=1e-8"
        } else {
            "reltol=1e-9 abstol=1e-15 vntol=1e-12"
        };
        format!(
            "vd supply 0 {supply}\nvg g 0 {gate}\nvb b 0 {bulk}\nvs s 0 0\nrl supply d 2k\ncl d 0 500f\n\
             m1 d g s b mm l=1u w=5u m=2 ad=2p as=3p pd=7u ps=9u nrd=2 nrs=3\n\
             .model mm {polarity} level=8 version={} nqsmod={} capmod={} noimod={noimod} vth0={} k1=0.5 k2=-0.02 tox=8n rsh=25 cgso=3e-10 cgdo=2e-10 cj=1m cjsw=1e-10 cjswg=2e-10\n\
             .options temp=85 tnom=27 {tolerances} gmin=1e-12\n",
            self.revision,
            self.nqs,
            self.capmod,
            0.6 * sign
        )
    }
}

struct Capture {
    scratch: Scratch,
    stdout: String,
}

impl Capture {
    fn run(oracle: &Ngspice, deck: &str) -> Result<Self, String> {
        let scratch = Scratch::new("native-bsim3v32")?;
        fs::write(scratch.path().join("reference.cir"), deck).map_err(|error| error.to_string())?;
        let result = oracle.run(scratch.path(), &["-b", "-n", "reference.cir"])?;
        result.require_success("native BSIM3 v3.2 oracle")?;
        if String::from_utf8_lossy(&result.stderr).contains("Error") {
            return Err(result.transcript());
        }
        let stdout = String::from_utf8(result.stdout).map_err(|error| error.to_string())?;
        Ok(Self { scratch, stdout })
    }

    fn read(&self, file: &str) -> Result<String, String> {
        let path = self.scratch.path().join(file);
        fs::read_to_string(&path).map_err(|error| format!("{}: {error}", path.display()))
    }
}

fn row(table: &mut String, key: &str, values: impl IntoIterator<Item = f64>) -> Result<(), String> {
    table.push_str(key);
    for value in values {
        if !value.is_finite() {
            return Err(format!("{key}: nonfinite reference output"));
        }
        write!(table, " {value:.17e}").map_err(|error| error.to_string())?;
    }
    table.push('\n');
    Ok(())
}

fn circuit(oracle: &Ngspice, model: Model, noimod: i8, table: &mut String) -> Result<(), String> {
    let deck = format!(
        "Native BSIM3 v3.2 circuit reference\n{}.control\n\
         set numdgt=17\nop\nlet p0=v(d)\nlet p1=i(vd)\nlet p2=@m1[gm]\nlet p3=@m1[gds]\nlet p4=@m1[capbd]\n\
         print p0 p1 p2 p3 p4\nac dec 1 1meg 100meg\nlet a0=real(v(d))\nlet a1=imag(v(d))\n\
         wrdata ac.tsv a0 a1\nnoise v(d) vg dec 1 1meg 100meg\nsetplot noise1\nwrdata noise.tsv onoise_spectrum\nquit\n.endc\n.end\n",
        model.deck(noimod, None)
    );
    let capture = Capture::run(oracle, &deck)?;
    let mut values = Vec::new();
    for index in 0..5 {
        let printed = printed(&capture.stdout, &format!("p{index}"), 1)?;
        values.push(scalar(printed[0])?);
    }
    let ac = numeric_rows(&capture.read("ac.tsv")?, 4)?;
    let noise = numeric_rows(&capture.read("noise.tsv")?, 2)?;
    if ac.len() != 3 || noise.len() != 3 {
        return Err("expected three AC and noise samples".to_owned());
    }
    for ((ac, noise), frequency) in ac.iter().zip(&noise).zip([1e6_f64, 1e7, 1e8]) {
        // The native logarithmic sweep constructs successive decades by
        // floating-point multiplication, not literal decimal frequencies.
        // Match every reported axis exactly and admit only the few ULPs
        // introduced by the two decade steps (not a tolerance on results).
        if ac[0].to_bits().abs_diff(frequency.to_bits()) > 4
            || ac[0].to_bits() != ac[2].to_bits()
            || ac[0].to_bits() != noise[0].to_bits()
        {
            return Err(format!(
                "invalid AC/noise frequency axis: {ac:?}, {noise:?}"
            ));
        }
        values.extend([ac[1], ac[3]]);
    }
    values.extend(noise.iter().map(|row| row[1]));
    row(table, &model.key(noimod), values)
}

fn transient(
    oracle: &Ngspice,
    model: Model,
    direction: i8,
    table: &mut String,
) -> Result<(), String> {
    let mut variables = String::from("v(d) v(m1#drain) v(m1#source) i(vd) i(vg) i(vs) i(vb)");
    if model.nqs != 0 {
        variables.push_str(" v(m1#charge)");
    }
    let deck = format!(
        "Native BSIM3 v3.2 transient reference\n{}.control\n\
         set numdgt=17\nset num_threads=1\nset wr_singlescale\nsave {variables}\n\
         tran 0.5p 2.1n 0 0.5p\nwrdata transient.tsv {variables}\nquit\n.endc\n.end\n",
        model.deck(1, Some(direction))
    );
    let capture = Capture::run(oracle, &deck)?;
    let data = Samples::parse(&capture.read("transient.tsv")?, 8 + usize::from(model.nqs))?;
    let key = model.key(direction);
    for time in TIMES {
        row(table, &key, std::iter::once(time).chain(data.at(time)?))?;
    }
    Ok(())
}

const LIFECYCLE_BODY: &str = "BSIM3 lifecycle\nvd d 0 0.1\nvg g 0 1.5\n\
    m1 d g 0 0 mm l=5u w=5u ad=10p as=10p pd=12u ps=12u nrd=0 nrs=0\n\
    m2 d g 0 0 mm w=5u ad=10p as=10p pd=12u ps=12u nrd=0 nrs=0\n\
    .model mm nmos level=8 version=VERSION lmlt=1.2 cj=1m cjsw=2e-10 cjswg=3e-10 tcj=0.001 tcjsw=0.002 tcjswg=0.003\n\
    .options temp=27 tnom=27\n";
const KEYS: [&str; 4] = ["@m1[l]", "@m2[l]", "@m1[capbd]", "@m2[capbd]"];
const SCRIPT: [&str; 11] = [
    "op",
    "op",
    "set temp=77",
    "op",
    "op",
    "set temp=27",
    "op",
    "dc temp 27 77 25",
    "op",
    "reset",
    "op",
];
const MIXED_SCRIPT: [&str; 12] = [
    "op",
    "set temp=77",
    "op",
    "op",
    "option tnom=42",
    "op",
    "set temp=27",
    "op",
    "dc temp 27 77 25",
    "op",
    "reset",
    "op",
];

#[derive(Clone, Copy)]
struct Density {
    mask: u8,
    explicit_tnom: u8,
}

fn lifecycle_deck(revision: &str, mixed: Option<Density>) -> String {
    let mut body = LIFECYCLE_BODY.replace("VERSION", revision);
    let script: &[&str] = if let Some(Density {
        mask,
        explicit_tnom,
    }) = mixed
    {
        for (index, field) in [" cj=1m", " cjsw=2e-10", " cjswg=3e-10"]
            .into_iter()
            .enumerate()
        {
            if mask & (1 << index) == 0 {
                body = body.replace(field, "");
            }
        }
        if explicit_tnom != 0 {
            body = body.replace(" lmlt=1.2", " lmlt=1.2 tnom=27");
        }
        body.push_str(".control\nset num_threads=1\nset numdgt=17\n");
        &MIXED_SCRIPT
    } else {
        body.push_str(".control\nset numdgt=17\n");
        &SCRIPT
    };
    for &command in script {
        body.push_str(command);
        body.push('\n');
        if command == "op" {
            body.push_str("print ");
            body.push_str(&KEYS.join(" "));
            body.push('\n');
        }
    }
    body.push_str("quit\n.endc\n.end\n");
    body
}

fn lifecycle(
    oracle: &Ngspice,
    revision: &str,
    mixed: Option<Density>,
    table: &mut String,
) -> Result<(), String> {
    let capture = Capture::run(oracle, &lifecycle_deck(revision, mixed))?;
    let columns = KEYS
        .into_iter()
        .map(|name| {
            printed(&capture.stdout, name, 7)?
                .into_iter()
                .map(scalar)
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<Vec<_>, _>>()?;
    for index in 0..7 {
        let key = mixed.map_or_else(
            || format!("{revision} {index}"),
            |case| format!("{revision} {} {} {index}", case.mask, case.explicit_tnom),
        );
        row(table, &key, columns.iter().map(|column| column[index]))?;
    }
    Ok(())
}

fn capture(oracle: &Ngspice) -> Result<[(&'static str, String); 4], String> {
    let mut circuit_table = CIRCUIT_HEADER.to_owned();
    let mut transient_table = TRANSIENT_HEADER.to_owned();
    let mut lifecycle_table = LIFECYCLE_HEADER.to_owned();
    let mut mixed_table = MIXED_HEADER.to_owned();
    for model in models() {
        for noimod in 1..=4 {
            circuit(oracle, model, noimod, &mut circuit_table)
                .map_err(|error| format!("circuit {}: {error}", model.key(noimod)))?;
        }
        for direction in [1, -1] {
            transient(oracle, model, direction, &mut transient_table)
                .map_err(|error| format!("transient {}: {error}", model.key(direction)))?;
        }
    }
    for revision in REVISIONS {
        lifecycle(oracle, revision, None, &mut lifecycle_table)?;
        for mask in 0..8 {
            for explicit_tnom in 0..=1 {
                lifecycle(
                    oracle,
                    revision,
                    Some(Density {
                        mask,
                        explicit_tnom,
                    }),
                    &mut mixed_table,
                )
                .map_err(|error| format!("lifecycle {revision} {mask} {explicit_tnom}: {error}"))?;
            }
        }
    }
    Ok([
        ("circuit.tsv", circuit_table),
        ("transient.tsv", transient_table),
        ("lifecycle.tsv", lifecycle_table),
        ("lifecycle-mixed.tsv", mixed_table),
    ])
}

/// Compare the complete ordered rows as binary64 values, not the original
/// Python decimal spelling. The revision is a textual selector, not a number.
fn check_table(expected: &str, actual: &str) -> Result<(), String> {
    let mut expected = expected.lines();
    let mut actual = actual.lines();
    for _ in 0..2 {
        let header = expected.next().ok_or("missing committed header")?;
        if !header.starts_with('#') || actual.next() != Some(header) {
            return Err("reference header differs".to_owned());
        }
    }
    let mut expected = expected.peekable();
    if expected.peek().is_none() {
        return Err("empty committed reference table".to_owned());
    }
    for (index, want) in expected.enumerate() {
        let got = actual
            .next()
            .ok_or_else(|| format!("missing generated row {}", index + 1))?;
        let mut want = want.split_whitespace();
        let mut got = got.split_whitespace();
        let revision = want.next().ok_or("missing committed revision")?;
        if !REVISIONS.contains(&revision) || got.next() != Some(revision) {
            return Err(format!("revision differs at row {}", index + 1));
        }
        let want = want.map(scalar).collect::<Result<Vec<_>, _>>()?;
        let got = got.map(scalar).collect::<Result<Vec<_>, _>>()?;
        if want.len() != got.len() || want.is_empty() {
            return Err(format!("column count differs at row {}", index + 1));
        }
        for (col, (&want, got)) in want.iter().zip(got).enumerate() {
            if want.to_bits() != got.to_bits() {
                return Err(format!(
                    "row {}, column {}: {want:.17e} != {got:.17e}",
                    index + 1,
                    col + 2
                ));
            }
        }
    }
    if actual.next().is_some() {
        return Err("extra generated rows".to_owned());
    }
    Ok(())
}

pub(super) fn main(root: &Path, args: &[String]) -> Result<(), String> {
    let mut arguments = args.iter();
    let mut path = None;
    let mut capture_mode = None;
    while let Some(argument) = arguments.next() {
        match argument.as_str() {
            "--ngspice" if path.is_none() => {
                path = Some(PathBuf::from(arguments.next().ok_or(USAGE)?));
            }
            "--check" if capture_mode.is_none() => capture_mode = Some(false),
            "--capture" if capture_mode.is_none() => capture_mode = Some(true),
            _ => return Err(USAGE.to_owned()),
        }
    }
    let mut limits = OracleLimits::default();
    limits.simulation.timeout = Duration::from_secs(30);
    let oracle = ngspice::locate(path.as_deref(), root, limits)?;
    let scratch = Scratch::new("native-bsim3-version")?;
    let version = oracle.run(scratch.path(), &["--version"])?;
    version.require_success("ngspice version")?;
    if oracle.version != "ngspice-47" || !version.transcript().contains("KLU Direct Linear Solver")
    {
        return Err(format!(
            "native BSIM3 witnesses require ngspice 47 with KLU, got {}",
            oracle.version
        ));
    }
    for (file, table) in capture(&oracle)? {
        let relative = format!("{DIRECTORY}/{file}");
        if capture_mode == Some(true) {
            super::ifparm::emit(root, &relative, &table, false)?;
        } else {
            let committed =
                fs::read_to_string(root.join(&relative)).map_err(|error| error.to_string())?;
            check_table(&committed, &table).map_err(|error| format!("{relative}: {error}"))?;
            println!(
                "{relative}: reproduces {} rows exactly",
                table.lines().count() - 2
            );
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_comparison_checks_shape_keys_and_finiteness() {
        let expected = "# a\n# b\n3.2 1 2.0\n";
        assert!(check_table(expected, "# a\n# b\n3.2 1 2e0\n").is_ok());
        assert!(check_table("# a\n# b\n", "# a\n# b\n").is_err());
        for malformed in [
            "# a\n# b\n3.2.2 1 2\n",
            "# a\n# b\n3.2 1\n",
            "# a\n# b\n3.2 1 NaN\n",
            "# a\n# b\n",
            "# a\n# b\n3.2 1 2\n3.2 1 2\n",
            "# a\n# b\n3.2 1 2.0000000000000004\n",
        ] {
            assert!(check_table(expected, malformed).is_err(), "{malformed}");
        }
    }

    #[test]
    fn model_and_lifecycle_matrix_is_complete() {
        assert_eq!(models().count(), 64);
        assert_eq!(SCRIPT.iter().filter(|&&command| command == "op").count(), 7);
        assert_eq!(
            MIXED_SCRIPT
                .iter()
                .filter(|&&command| command == "op")
                .count(),
            7
        );
        let mixed = lifecycle_deck(
            "3.2.4",
            Some(Density {
                mask: 5,
                explicit_tnom: 1,
            }),
        );
        assert!(mixed.contains("version=3.2.4 lmlt=1.2 tnom=27 cj=1m cjswg=3e-10"));
        assert!(!mixed.contains(" cjsw="));
    }
}

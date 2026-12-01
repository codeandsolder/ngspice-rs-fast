//! Independent ngspice 47 witnesses for the four BSIM3 v3.2 releases.
use super::reference_table::{printed, read, scalar};
use ngspice_conformance::ngspice::{self, Ngspice, OracleLimits, Scratch};
use std::fmt::Write as _;
use std::{
    fs,
    path::{Path, PathBuf},
};

const DIRECTORY: &str = "tests/fixtures/native_bsim3v32";
const USAGE: &str = "usage: cargo xtask native-bsim3-fixtures [--ngspice <PATH>] [--check] [--table <circuit|transient|lifecycle|lifecycle-mixed>]";
const REVISIONS: [&str; 4] = ["3.2", "3.2.2", "3.2.3", "3.2.4"];
const SIGNS: [i8; 2] = [1, -1];
const TIMES: [f64; 8] = [
    0.25e-9, 0.5e-9, 0.75e-9, 1e-9, 1.25e-9, 1.5e-9, 1.75e-9, 2e-9,
];
const LIFECYCLE: &str = "BSIM3 lifecycle\nvd d 0 0.1\nvg g 0 1.5\nm1 d g 0 0 mm l=5u w=5u ad=10p as=10p pd=12u ps=12u nrd=0 nrs=0\nm2 d g 0 0 mm w=5u ad=10p as=10p pd=12u ps=12u nrd=0 nrs=0\n.model mm nmos level=8 version=VERSION lmlt=1.2 cj=1m cjsw=2e-10 cjswg=3e-10 tcj=0.001 tcjsw=0.002 tcjswg=0.003\n.options temp=27 tnom=27\n";
const KEYS: [&str; 4] = ["@m1[l]", "@m2[l]", "@m1[capbd]", "@m2[capbd]"];

#[derive(Clone, Copy)]
struct Case {
    revision: &'static str,
    sign: i8,
    nqs: u8,
    capmod: u8,
}

fn cases() -> impl Iterator<Item = Case> {
    REVISIONS.into_iter().flat_map(|revision| {
        SIGNS.into_iter().flat_map(move |sign| {
            (0..=1).flat_map(move |nqs| {
                (0..=3).map(move |capmod| Case {
                    revision,
                    sign,
                    nqs,
                    capmod,
                })
            })
        })
    })
}

impl Case {
    fn body(self, noimod: u8, direction: Option<i8>) -> String {
        let sign = f64::from(self.sign);
        let family = if self.sign > 0 { "nmos" } else { "pmos" };
        let (supply, gate, body, tolerances) = direction.map_or_else(
            || {
                (
                    1.8 * sign,
                    format!("dc {} ac 1", 1.5 * sign),
                    -0.25 * sign,
                    "reltol=1e-9 abstol=1e-15 vntol=1e-12",
                )
            },
            |direction| {
                (
                    (if direction > 0 { 1.8 } else { -0.8 }) * sign,
                    format!("sin({} {} 500meg)", 1.5 * sign, 0.3 * sign),
                    (if direction > 0 { -0.3 } else { -1.1 }) * sign,
                    "reltol=1e-6 abstol=1e-12 vntol=1e-8",
                )
            },
        );
        format!(
            "vd supply 0 {supply}\nvg g 0 {gate}\nvb b 0 {body}\nvs s 0 0\nrl supply d 2k\ncl d 0 500f\nm1 d g s b mm l=1u w=5u m=2 ad=2p as=3p pd=7u ps=9u nrd=2 nrs=3\n.model mm {family} level=8 version={} nqsmod={} capmod={} noimod={noimod} vth0={} k1=0.5 k2=-0.02 tox=8n rsh=25 cgso=3e-10 cgdo=2e-10 cj=1m cjsw=1e-10 cjswg=2e-10\n.options temp=85 tnom=27 {tolerances} gmin=1e-12\n",
            self.revision,
            self.nqs,
            self.capmod,
            0.6 * sign,
        )
    }

    fn key(self, selector: i8) -> String {
        format!(
            "{} {} {} {} {selector}",
            self.revision, self.sign, self.nqs, self.capmod
        )
    }
}

fn run(oracle: &Ngspice, deck: &str) -> Result<(Scratch, String), String> {
    let scratch = Scratch::new("native-bsim3v32")?;
    fs::write(scratch.path().join("reference.cir"), deck).map_err(|error| error.to_string())?;
    let result = oracle.run(scratch.path(), &["-b", "-n", "reference.cir"])?;
    result.require_success("native BSIM3 v3.2 reference")?;
    if String::from_utf8_lossy(&result.stderr).contains("Error") {
        return Err(format!("{}\n{deck}", result.transcript()));
    }
    let log = String::from_utf8(result.stdout).map_err(|error| error.to_string())?;
    Ok((scratch, log))
}

fn printed_numbers(log: &str, name: &str, count: usize) -> Result<Vec<f64>, String> {
    printed(log, name, count)?.into_iter().map(scalar).collect()
}

fn emit_row(
    table: &mut String,
    key: &str,
    values: impl IntoIterator<Item = f64>,
) -> Result<(), String> {
    table.push_str(key);
    for value in values {
        if !value.is_finite() {
            return Err("nonfinite reference result".into());
        }
        write!(table, " {value:.16e}").map_err(|error| error.to_string())?;
    }
    table.push('\n');
    Ok(())
}

fn circuit(oracle: &Ngspice) -> Result<String, String> {
    let mut table = String::from(
        "# native ngspice 47, common-source with series primes, complex gain and noise amplitudes\n# version sign nqs capmod noimod voltage drain_current gm gds capbd ac1_real ac1_imag ac2_real ac2_imag ac3_real ac3_imag noise1 noise2 noise3\n",
    );
    for case in cases() {
        for noimod in 1..=4 {
            let deck = format!(
                "Native BSIM3 v3.2 circuit reference\n{}.control\nset numdgt=17\nset num_threads=1\nop\nlet p0=v(d)\nlet p1=i(vd)\nlet p2=@m1[gm]\nlet p3=@m1[gds]\nlet p4=@m1[capbd]\nprint p0 p1 p2 p3 p4\nac dec 1 1meg 100meg\nlet a0=real(v(d))\nlet a1=imag(v(d))\nwrdata ac.tsv a0 a1\nnoise v(d) vg dec 1 1meg 100meg\nsetplot noise1\nwrdata noise.tsv onoise_spectrum\nquit\n.endc\n.end\n",
                case.body(noimod, None),
            );
            let (scratch, log) = run(oracle, &deck)?;
            let mut values = Vec::new();
            for index in 0..5 {
                values.extend(printed_numbers(&log, &format!("p{index}"), 1)?);
            }
            let ac = read(&scratch, "ac.tsv", 4, Some(3))?;
            let noise = read(&scratch, "noise.tsv", 2, Some(3))?;
            if ac
                .iter()
                .zip(&noise)
                .any(|(a, n)| a[0].to_bits() != n[0].to_bits() || a[0].to_bits() != a[2].to_bits())
            {
                return Err(format!(
                    "invalid AC/noise sample axes: {}",
                    case.key(noimod.cast_signed())
                ));
            }
            values.extend(ac.iter().flat_map(|row| [row[1], row[3]]));
            values.extend(noise.iter().map(|row| row[1]));
            emit_row(&mut table, &case.key(noimod.cast_signed()), values)?;
        }
    }
    Ok(table)
}

fn lifecycle_body(revision: &str, selectors: Option<(u8, bool)>) -> String {
    let mut body = LIFECYCLE.replace("VERSION", revision);
    if let Some((mask, nominal)) = selectors {
        for (index, field) in [" cj=1m", " cjsw=2e-10", " cjswg=3e-10"]
            .into_iter()
            .enumerate()
        {
            if mask & (1 << index) == 0 {
                body = body.replace(field, "");
            }
        }
        if nominal {
            body = body.replace(" lmlt=1.2", " lmlt=1.2 tnom=27");
        }
    }
    body
}

fn lifecycle_case(
    oracle: &Ngspice,
    revision: &str,
    selectors: Option<(u8, bool)>,
    table: &mut String,
) -> Result<(), String> {
    let mut deck = lifecycle_body(revision, selectors);
    let regular = [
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
    let mixed = [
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
    let script = if selectors.is_some() {
        mixed.as_slice()
    } else {
        regular.as_slice()
    };
    deck.push_str(".control\nset num_threads=1\nset numdgt=17\n");
    for command in script {
        writeln!(deck, "{command}").map_err(|error| error.to_string())?;
        if *command == "op" {
            writeln!(deck, "print {}", KEYS.join(" ")).map_err(|error| error.to_string())?;
        }
    }
    deck.push_str("quit\n.endc\n.end\n");
    let (_scratch, log) = run(oracle, &deck)?;
    let columns = KEYS
        .iter()
        .map(|key| printed_numbers(&log, key, 7))
        .collect::<Result<Vec<_>, _>>()?;
    for index in 0..7 {
        let key = match selectors {
            Some((mask, nominal)) => format!("{revision} {mask} {} {index}", u8::from(nominal)),
            None => format!("{revision} {index}"),
        };
        emit_row(table, &key, columns.iter().map(|col| col[index]))?;
    }
    Ok(())
}

fn lifecycle(oracle: &Ngspice, mixed: bool) -> Result<String, String> {
    let mut table = if mixed {
        String::from(
            "# native ngspice 47: mixed density presence, nominal changes, temp sweep, reset\n# revision given_mask explicit_tnom op_index explicit_L omitted_L explicit_Cbd omitted_Cbd\n",
        )
    } else {
        String::from(
            "# native ngspice 47: repeated OP, hot repeats, DC temperature sweep, reset\n# revision op_index explicit_L omitted_L explicit_Cbd omitted_Cbd\n",
        )
    };
    for revision in REVISIONS {
        if mixed {
            for mask in 0..8 {
                for nominal in [false, true] {
                    lifecycle_case(oracle, revision, Some((mask, nominal)), &mut table)?;
                }
            }
        } else {
            lifecycle_case(oracle, revision, None, &mut table)?;
        }
    }
    Ok(table)
}

fn interpolate(rows: &[Vec<f64>], time: f64) -> Result<Vec<f64>, String> {
    let right = rows.partition_point(|row| row[0] < time);
    if right == 0 || right == rows.len() {
        return Err(format!("reference does not bracket {time:e}"));
    }
    let (lo, hi) = (&rows[right - 1], &rows[right]);
    let fraction = (time - lo[0]) / (hi[0] - lo[0]);
    // Preserve independent rounding of the Python generator's product.
    Ok(lo
        .iter()
        .zip(hi)
        .skip(1)
        .map(|(&a, &b)| {
            let delta = fraction * (b - a);
            a + delta
        })
        .collect())
}

fn transient(oracle: &Ngspice) -> Result<String, String> {
    let mut table = String::from(
        "# native ngspice 47 loaded circuit transient, Gear/trapezoid defaults\n# version sign nqs capmod direction time v(d) v(m1#drain) v(m1#source) i(vd) i(vg) i(vs) i(vb) [v(m1#charge)]\n",
    );
    for case in cases() {
        for direction in SIGNS {
            let variables = if case.nqs == 0 {
                "v(d) v(m1#drain) v(m1#source) i(vd) i(vg) i(vs) i(vb)"
            } else {
                "v(d) v(m1#drain) v(m1#source) i(vd) i(vg) i(vs) i(vb) v(m1#charge)"
            };
            let deck = format!(
                "Native BSIM3 v3.2 transient reference\n{}.control\nset numdgt=17\nset num_threads=1\nset wr_singlescale\nsave {variables}\ntran 0.5p 2.1n 0 0.5p\nwrdata transient.tsv {variables}\nquit\n.endc\n.end\n",
                case.body(1, Some(direction)),
            );
            let (scratch, _) = run(oracle, &deck)?;
            let rows = read(&scratch, "transient.tsv", 8 + usize::from(case.nqs), None)?;
            for time in TIMES {
                emit_row(
                    &mut table,
                    &case.key(direction),
                    std::iter::once(time).chain(interpolate(&rows, time)?),
                )?;
            }
        }
    }
    Ok(table)
}

#[derive(Clone, Copy)]
enum Table {
    Circuit,
    Lifecycle,
    Mixed,
    Transient,
}

impl Table {
    const ALL: [Self; 4] = [Self::Circuit, Self::Lifecycle, Self::Mixed, Self::Transient];

    const fn name(self) -> &'static str {
        match self {
            Self::Circuit => "circuit",
            Self::Lifecycle => "lifecycle",
            Self::Mixed => "lifecycle-mixed",
            Self::Transient => "transient",
        }
    }

    fn generate(self, oracle: &Ngspice) -> Result<String, String> {
        match self {
            Self::Circuit => circuit(oracle),
            Self::Lifecycle => lifecycle(oracle, false),
            Self::Mixed => lifecycle(oracle, true),
            Self::Transient => transient(oracle),
        }
    }
}

// Compare revision identity and every parsed numeric value, independent of
// the old formatter's choice of decimal spelling. Do not modify goldens.
fn check_table(expected: &str, actual: &str) -> Result<(), String> {
    let expected = expected.lines().collect::<Vec<_>>();
    let actual = actual.lines().collect::<Vec<_>>();
    if expected.len() != actual.len() {
        return Err(format!(
            "expected {} lines, got {}",
            expected.len(),
            actual.len()
        ));
    }
    for (index, (&want, &got)) in expected.iter().zip(&actual).enumerate() {
        if want.starts_with('#') {
            if want != got {
                return Err(format!("header {} differs", index + 1));
            }
            continue;
        }
        let want = want.split_whitespace().collect::<Vec<_>>();
        let got = got.split_whitespace().collect::<Vec<_>>();
        if want.len() != got.len() || want.first() != got.first() {
            return Err(format!("row {} width or revision differs", index + 1));
        }
        for (column, (&want, &got)) in want.iter().zip(&got).enumerate().skip(1) {
            let (want, got) = (scalar(want)?, scalar(got)?);
            if want.to_bits() != got.to_bits() && !(want == 0. && got == 0.) {
                return Err(format!(
                    "row {}, column {}: {want:.17e} != {got:.17e}",
                    index + 1,
                    column + 1
                ));
            }
        }
    }
    Ok(())
}

pub(super) fn main(root: &Path, args: &[String]) -> Result<(), String> {
    let (mut path, mut check, mut selected) = (None, false, None);
    let mut args = args.iter();
    while let Some(argument) = args.next() {
        match argument.as_str() {
            "--ngspice" if path.is_none() => path = Some(PathBuf::from(args.next().ok_or(USAGE)?)),
            "--check" if !check => check = true,
            "--table" if selected.is_none() => {
                let name = args.next().ok_or(USAGE)?;
                selected = Some(
                    Table::ALL
                        .into_iter()
                        .find(|table| table.name() == name)
                        .ok_or(USAGE)?,
                );
            }
            _ => return Err(USAGE.into()),
        }
    }
    let oracle = ngspice::locate(path.as_deref(), root, OracleLimits::default())?;
    if oracle.version != "ngspice-47" {
        return Err(format!("expected ngspice 47, got {}", oracle.version));
    }
    let tables = selected.map_or_else(|| Table::ALL.to_vec(), |table| vec![table]);
    for table in tables {
        let text = table.generate(&oracle)?;
        let relative = format!("{DIRECTORY}/{}.tsv", table.name());
        if check {
            let existing = fs::read_to_string(root.join(&relative))
                .map_err(|error| format!("{relative}: {error}"))?;
            check_table(&existing, &text).map_err(|error| format!("{relative}: {error}"))?;
            println!("{relative}: all reference values reproduce exactly");
        } else {
            super::ifparm::emit(root, &relative, &text, false)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::super::reference_table::numeric_rows;
    use super::*;
    #[test]
    fn complete_case_matrix_and_strict_reference_data() -> Result<(), String> {
        assert_eq!(cases().count(), 64);
        assert!(numeric_rows("0 1\n1 NaN", 2).is_err());

        assert!(numeric_rows("0 1\n1", 2).is_err());
        assert_eq!(
            interpolate(&numeric_rows("0 1 -2\n2 5 0", 3)?, 0.5)?,
            [2., -1.5]
        );
        assert!(interpolate(&numeric_rows("0 1\n2 5", 2)?, 3.).is_err());
        check_table("# test\n3.2.4 1 -0\n", "# test\n3.2.4 1e0 0\n")?;
        assert!(check_table("3.2.4 1\n", "3.2.3 1\n").is_err());
        assert!(check_table("3.2.4 1\n", "3.2.4 2\n").is_err());
        assert!(check_table("3.2.4 1\n", "3.2.4 1\n3.2.4 2\n").is_err());
        Ok(())
    }
}

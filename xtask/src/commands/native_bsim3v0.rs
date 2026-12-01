//! Independent ngspice-47 circuit and transient witnesses for native BSIM3 v3.0.
use ngspice_conformance::{
    fixtures::{
        bsim3v0::cases,
        reference_table::{Capture, Samples, check_table, ngspice47_klu, numeric_rows, row},
    },
    ngspice::Ngspice,
};
use std::{
    fs,
    path::{Path, PathBuf},
};

const DIRECTORY: &str = "tests/fixtures/native_bsim3v0";
const USAGE: &str = "usage: cargo xtask native-bsim3v0-fixtures [--ngspice <PATH>] [--check | --capture] [--table <circuit|transient>]";
fn circuit(oracle: &Ngspice) -> Result<String, String> {
    let mut table = String::from(
        "# sign orientation squares capmod nqs noimod temp v(d) i(vd) gain.re gain.im noise\n",
    );
    for case in cases() {
        let noimod = if case.temperature == 0 { 1 } else { 2 };
        let deck = format!(
            "{}.control\nset numdgt=17\nset wr_singlescale\nop\nwrdata op.tsv v(d) i(vd)\nac lin 1 1meg 1meg\nwrdata ac.tsv v(d)\nnoise v(d) vg lin 1 1meg 1meg\nsetplot noise1\nwrdata noise.tsv onoise_spectrum\nquit\n.endc\n.end\n",
            case.body(false, noimod)
        );
        let capture = Capture::run(oracle, &deck, "native-bsim3v0")?;
        let op = numeric_rows(&capture.read("op.tsv")?, 3)?;
        let ac = numeric_rows(&capture.read("ac.tsv")?, 3)?;
        let noise = numeric_rows(&capture.read("noise.tsv")?, 2)?;
        if [op.len(), ac.len(), noise.len()] != [1, 1, 1] {
            return Err(format!(
                "expected one OP/AC/noise sample: {}",
                case.key(noimod)
            ));
        }
        if ac[0][0].to_bits() != 1e6_f64.to_bits() || ac[0][0].to_bits() != noise[0][0].to_bits() {
            return Err(format!("invalid AC/noise axes: {}", case.key(noimod)));
        }
        row(
            &mut table,
            &case.key(noimod),
            [op[0][1], op[0][2], ac[0][1], ac[0][2], noise[0][1]],
        )?;
    }
    Ok(table)
}

fn transient(oracle: &Ngspice) -> Result<String, String> {
    let mut table = String::from(
        "# sign orientation squares capmod nqs noimod temp time v(d) v(m1#drain) v(m1#source) i(vd) i(vg) i(vs) i(vb) [v(m1#charge)]\n",
    );
    for case in cases().filter(|case| case.squares == 2) {
        let variables = if case.nqs == 0 {
            "v(d) v(m1#drain) v(m1#source) i(vd) i(vg) i(vs) i(vb)"
        } else {
            "v(d) v(m1#drain) v(m1#source) i(vd) i(vg) i(vs) i(vb) v(m1#charge)"
        };
        let deck = format!(
            "{}.control\nset numdgt=17\nset wr_singlescale\nsave {variables}\ntran 0.0625p 2.1n 0 0.0625p\nwrdata transient.tsv {variables}\nquit\n.endc\n.end\n",
            case.body(true, 1)
        );
        let capture = Capture::run(oracle, &deck, "native-bsim3v0")?;
        let samples = Samples::parse(&capture.read("transient.tsv")?, 8 + usize::from(case.nqs))?;
        for index in 1..=8 {
            let time = f64::from(index) * 0.25e-9;
            row(
                &mut table,
                &case.key(1),
                std::iter::once(time).chain(samples.at(time)?),
            )?;
        }
    }
    Ok(table)
}

#[derive(Clone, Copy)]
enum Table {
    Circuit,
    Transient,
}

impl Table {
    const ALL: [Self; 2] = [Self::Circuit, Self::Transient];
    const fn name(self) -> &'static str {
        match self {
            Self::Circuit => "circuit",
            Self::Transient => "transient",
        }
    }
    fn generate(self, oracle: &Ngspice) -> Result<String, String> {
        match self {
            Self::Circuit => circuit(oracle),
            Self::Transient => transient(oracle),
        }
    }
}

pub(super) fn main(root: &Path, args: &[String]) -> Result<(), String> {
    let (mut path, mut capture_mode, mut selected) = (None, None, None);
    let mut args = args.iter();
    while let Some(argument) = args.next() {
        match argument.as_str() {
            "--ngspice" if path.is_none() => path = Some(PathBuf::from(args.next().ok_or(USAGE)?)),
            "--check" if capture_mode.is_none() => capture_mode = Some(false),
            "--capture" if capture_mode.is_none() => capture_mode = Some(true),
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
    let oracle = ngspice47_klu(root, path.as_deref())?;
    let tables = selected.map_or_else(|| Table::ALL.to_vec(), |table| vec![table]);
    for table in tables {
        let text = table.generate(&oracle)?;
        let relative = format!("{DIRECTORY}/{}.tsv", table.name());
        if capture_mode != Some(true) {
            let existing = fs::read_to_string(root.join(&relative))
                .map_err(|error| format!("{relative}: {error}"))?;
            check_table(&existing, &text, 1, 0).map_err(|error| format!("{relative}: {error}"))?;
            println!("{relative}: all reference values reproduce exactly");
        } else {
            super::ifparm::emit(root, &relative, &text, false)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn complete_case_matrix() {
        assert_eq!(cases().count(), 96);
        assert_eq!(cases().filter(|case| case.squares == 2).count(), 48);
    }
}

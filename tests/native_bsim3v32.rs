//! Native ngspice-47 reference circuits, through the actual solver and source parser.
use std::path::Path;

use ngspice_rs::analysis::{Plot, RunConfig};
use ngspice_rs::netlist::{Parser, source::parse_deck_text};
use ngspice_rs::primitives::{Complex, SpiceResult};

struct Case<'a> {
    version: &'a str,
    sign: f64,
    nqs: i32,
    capmod: i32,
    noimod: i32,
}

impl<'a> Case<'a> {
    fn parse(fields: &mut std::str::SplitWhitespace<'a>) -> anyhow::Result<Self> {
        Ok(Self {
            version: fields.next().ok_or_else(|| anyhow::anyhow!("version"))?,
            sign: fields
                .next()
                .ok_or_else(|| anyhow::anyhow!("polarity"))?
                .parse()?,
            nqs: fields
                .next()
                .ok_or_else(|| anyhow::anyhow!("nqsmod"))?
                .parse()?,
            capmod: fields
                .next()
                .ok_or_else(|| anyhow::anyhow!("capmod"))?
                .parse()?,
            noimod: fields
                .next()
                .ok_or_else(|| anyhow::anyhow!("noimod"))?
                .parse()?,
        })
    }

    fn deck(&self, analysis: &str) -> String {
        let Self {
            version,
            sign,
            nqs,
            capmod,
            noimod,
        } = self;
        let family = if *sign > 0. { "nmos" } else { "pmos" };
        format!(
            "Native BSIM3 v3.2 circuit reference\n\
            vd supply 0 {}\nvg g 0 dc {} ac 1\nvb b 0 {}\nvs s 0 0\n\
            rl supply d 2k\ncl d 0 500f\n\
            m1 d g s b mm l=1u w=5u m=2 ad=2p as=3p pd=7u ps=9u nrd=2 nrs=3\n\
            .model mm {family} level=8 version={version} nqsmod={nqs} capmod={capmod} noimod={noimod} vth0={} k1=0.5 k2=-0.02 tox=8n rsh=25 cgso=3e-10 cgdo=2e-10 cj=1m cjsw=1e-10 cjswg=2e-10\n\
            .options temp=85 tnom=27 reltol=1e-9 abstol=1e-15 vntol=1e-12 gmin=1e-12\n{analysis}\n.end\n",
            1.8 * sign,
            1.5 * sign,
            -0.25 * sign,
            0.6 * sign
        )
    }
}

fn run(deck: &str) -> SpiceResult<Vec<Plot>> {
    let parsed = Parser::new()
        .parse_deck_with_output(&parse_deck_text(Path::new("native-v32.cir"), deck))?;
    let netlist = &parsed.netlist;
    let config = RunConfig::from_netlist(netlist)?;
    let plan = config.plan_for(&netlist.analyses[0])?;
    let mut circuit = config.circuit(netlist)?;
    let observations = ngspice_rs::analysis::observations::requests(
        plan.kind(),
        &parsed.output,
        &parsed.measurements,
        &parsed.fourier,
    );
    circuit.set_observations(&observations)?;
    plan.run_plots(&mut circuit, &config.context())
}

fn close(got: f64, expected: f64, rel: f64, abs: f64, label: &str, row: &str) {
    let tolerance = rel.mul_add(got.abs().max(expected.abs()), abs);
    assert!(
        (got - expected).abs() <= tolerance,
        "{label}: {got:.17e} != {expected:.17e}; {row}"
    );
}

fn value(plot: &Plot, name: &str, index: usize) -> Complex {
    plot.value(name, index)
        .unwrap_or_else(|| panic!("missing {name}"))
}

#[test]
fn native_dc_ac_and_noise() -> anyhow::Result<()> {
    let mut count = 0;
    for row in include_str!("fixtures/native_bsim3v32/circuit.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
    {
        let mut fields = row.split_whitespace();
        let case = Case::parse(&mut fields)?;
        let references = fields
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        assert_eq!(references.len(), 14);
        let plots = run(&case.deck(".save v(d) i(vd) @m1[gm] @m1[gds] @m1[capbd]\n.op"))?;
        let op = &plots[0];
        for (index, label) in ["v(d)", "i(vd)", "@m1[gm]", "@m1[gds]", "@m1[capbd]"]
            .into_iter()
            .enumerate()
        {
            close(
                value(op, label, 0).re,
                references[index],
                2e-6,
                1e-22,
                label,
                row,
            );
        }
        let plots = run(&case.deck(".ac dec 1 1meg 100meg"))?;
        let ac = &plots[0];
        for (index, expected) in references[5..11].as_chunks::<2>().0.iter().enumerate() {
            let gain = value(ac, "v(d)", index);
            close(gain.re, expected[0], 1e-5, 1e-9, "AC real", row);
            close(gain.im, expected[1], 1e-5, 1e-9, "AC imaginary", row);
        }
        let plots = run(&case.deck(".noise v(d) vg dec 1 1meg 100meg"))?;
        for (index, expected) in references[11..].iter().enumerate() {
            close(
                value(&plots[0], "onoise_spectrum", index).re,
                *expected,
                2e-5,
                1e-18,
                "noise",
                row,
            );
        }
        count += 1;
    }
    assert_eq!(count, 256);
    Ok(())
}

const LIFECYCLE_BODY: &str = "BSIM3 lifecycle\n\
        vd d 0 0.1\nvg g 0 1.5\n\
        m1 d g 0 0 mm l=5u w=5u ad=10p as=10p pd=12u ps=12u nrd=0 nrs=0\n\
        m2 d g 0 0 mm w=5u ad=10p as=10p pd=12u ps=12u nrd=0 nrs=0\n\
        .model mm nmos level=8 version=VERSION lmlt=1.2 cj=1m cjsw=2e-10 cjswg=3e-10 tcj=0.001 tcjsw=0.002 tcjswg=0.003\n\
        .options temp=27 tnom=27\n\
        .save @m1[l] @m2[l] @m1[capbd] @m2[capbd]\n\
        .control\nop\nop\noption temp=77\nop\nop\noption temp=27\nop\n\
        dc temp 27 77 25\nop\nreset\nop\nquit\n.endc\n.end\n";

#[test]
fn native_repeated_setup_and_temperature_lifecycle() -> anyhow::Result<()> {
    use ngspice_rs::cli::control::{ScriptLimits, run_file};
    let rows = include_str!("fixtures/native_bsim3v32/lifecycle.tsv");
    let rows = rows
        .lines()
        .filter(|row| !row.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 28);
    let temp = tempfile::tempdir()?;
    let path = temp.path().join("lifecycle.cir");
    for revision in ["3.2", "3.2.2", "3.2.3", "3.2.4"] {
        std::fs::write(&path, LIFECYCLE_BODY.replace("VERSION", revision))?;
        let mut output = Vec::new();
        let report = run_file(&path, true, ScriptLimits::default(), &mut output)?;
        let plots = report
            .plots
            .iter()
            .filter(|plot| plot.plot.name.starts_with("op"))
            .collect::<Vec<_>>();
        let witnesses = rows
            .iter()
            .filter(|row| row.split_whitespace().next() == Some(revision));
        assert_eq!(plots.len(), 7, "{}", String::from_utf8_lossy(&output));
        for (plot, row) in plots.into_iter().zip(witnesses) {
            let expected = row
                .split_whitespace()
                .skip(2)
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            for (name, expected) in ["@m1[l]", "@m2[l]", "@m1[capbd]", "@m2[capbd]"]
                .into_iter()
                .zip(expected)
            {
                close(
                    value(&plot.plot, name, 0).re,
                    expected,
                    2e-10,
                    1e-25,
                    name,
                    row,
                );
            }
        }
    }
    Ok(())
}

#[test]
fn native_mixed_density_and_nominal_setup_history() -> anyhow::Result<()> {
    use ngspice_rs::cli::control::{ScriptLimits, run_file};
    let rows = include_str!("fixtures/native_bsim3v32/lifecycle-mixed.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 448);
    let temp = tempfile::tempdir()?;
    let path = temp.path().join("lifecycle.cir");
    for group in rows.as_chunks::<7>().0 {
        let header = group[0].split_whitespace().collect::<Vec<_>>();
        let mut deck = LIFECYCLE_BODY.replace("VERSION", header[0]).replace(
            "op\nop\noption temp=77\nop\nop\noption temp=27",
            "op\noption temp=77\nop\nop\noption tnom=42\nop\noption temp=27",
        );
        let mask: u8 = header[1].parse()?;
        for (index, field) in [" cj=1m", " cjsw=2e-10", " cjswg=3e-10"]
            .into_iter()
            .enumerate()
        {
            if mask & (1 << index) == 0 {
                deck = deck.replace(field, "");
            }
        }
        if header[2] == "1" {
            deck = deck.replace(" lmlt=1.2", " lmlt=1.2 tnom=27");
        }
        std::fs::write(&path, deck)?;
        let mut output = Vec::new();
        let report = run_file(&path, true, ScriptLimits::default(), &mut output)?;
        let plots = report
            .plots
            .iter()
            .filter(|plot| plot.plot.name.starts_with("op"))
            .collect::<Vec<_>>();
        assert_eq!(plots.len(), 7, "{}", String::from_utf8_lossy(&output));
        for (plot, row) in plots.into_iter().zip(group) {
            let expected = row
                .split_whitespace()
                .skip(4)
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            for (name, expected) in ["@m1[l]", "@m2[l]", "@m1[capbd]", "@m2[capbd]"]
                .into_iter()
                .zip(expected)
            {
                close(
                    value(&plot.plot, name, 0).re,
                    expected,
                    2e-10,
                    1e-25,
                    name,
                    row,
                );
            }
        }
    }
    Ok(())
}

fn interpolated(plot: &Plot, times: &[f64], name: &str, time: f64) -> f64 {
    let right = times.partition_point(|&sample| sample < time);
    assert!(
        right > 0 && right < times.len(),
        "{time:e} outside transient grid"
    );
    let left = right - 1;
    let a = value(plot, name, left).re;
    let b = value(plot, name, right).re;
    let fraction = (time - times[left]) / (times[right] - times[left]);
    fraction.mul_add(b - a, a)
}

fn transient_deck(case: &Case<'_>, direction: i32) -> String {
    let sign = case.sign;
    let supply = if direction > 0 { 1.8 } else { -0.8 };
    let bulk = if direction > 0 { -0.3 } else { -1.1 };
    case.deck(".tran 0.5p 2.1n 0 0.5p")
        .replace(
            &format!("vd supply 0 {}", 1.8 * sign),
            &format!("vd supply 0 {}", supply * sign),
        )
        .replace(
            &format!("vg g 0 dc {} ac 1", 1.5 * sign),
            &format!("vg g 0 sin({} {} 500meg)", 1.5 * sign, 0.3 * sign),
        )
        .replace(
            &format!("vb b 0 {}", -0.25 * sign),
            &format!("vb b 0 {}", bulk * sign),
        )
        .replace(
            "reltol=1e-9 abstol=1e-15 vntol=1e-12",
            "reltol=1e-6 abstol=1e-12 vntol=1e-8",
        )
}

#[test]
fn native_loaded_transient_trajectories() -> anyhow::Result<()> {
    let rows = include_str!("fixtures/native_bsim3v32/transient.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 1024);
    for group in rows.as_chunks::<8>().0 {
        let mut fields = group[0].split_whitespace();
        let case = Case {
            version: fields.next().ok_or_else(|| anyhow::anyhow!("revision"))?,
            sign: fields
                .next()
                .ok_or_else(|| anyhow::anyhow!("polarity"))?
                .parse()?,
            nqs: fields
                .next()
                .ok_or_else(|| anyhow::anyhow!("NQS"))?
                .parse()?,
            capmod: fields
                .next()
                .ok_or_else(|| anyhow::anyhow!("CAPMOD"))?
                .parse()?,
            noimod: 1,
        };
        let direction: i32 = fields
            .next()
            .ok_or_else(|| anyhow::anyhow!("orientation"))?
            .parse()?;
        let plots = run(&transient_deck(&case, direction))?;
        let plot = &plots[0];
        let times = plot
            .column("time")
            .ok_or_else(|| anyhow::anyhow!("transient time"))?
            .iter()
            .map(|value| value.re)
            .collect::<Vec<_>>();
        let names = [
            "v(d)",
            "v(m1#drain)",
            "v(m1#source)",
            "i(vd)",
            "i(vg)",
            "i(vs)",
            "i(vb)",
            "v(m1#charge)",
        ];
        for row in group {
            let expected = row
                .split_whitespace()
                .skip(5)
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(expected.len(), if case.nqs == 1 { 9 } else { 8 });
            for (index, (name, reference)) in names.into_iter().zip(&expected[1..]).enumerate() {
                let absolute = match index {
                    0..=2 => 1e-8,
                    3..=6 => 1e-12,
                    _ => 1e-9,
                };
                close(
                    interpolated(plot, &times, name, expected[0]),
                    *reference,
                    2e-5,
                    absolute,
                    name,
                    row,
                );
            }
        }
    }
    Ok(())
}

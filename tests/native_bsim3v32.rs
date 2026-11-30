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
    let netlist = Parser::new().parse_deck(&parse_deck_text(Path::new("native-v32.cir"), deck))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let plan = config.plan_for(&netlist.analyses[0])?;
    let mut circuit = config.circuit(&netlist)?;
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

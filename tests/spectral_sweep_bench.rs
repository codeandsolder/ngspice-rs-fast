//! Opt-in whole-analysis spectral sweeps with bitwise output witnesses.
use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

use ngspice_rs::analysis::{Plot, PointSink, RunConfig};
use ngspice_rs::netlist::{Parser, source::parse_deck_text};
use ngspice_rs::primitives::{Complex, SpiceResult};

#[derive(Default)]
struct Witness {
    rows: usize,
    width: usize,
    digest: u64,
}

impl PointSink for Witness {
    fn begin(&mut self, header: &Plot) -> SpiceResult<()> {
        self.width = header.variable_count();
        Ok(())
    }

    fn point(&mut self, values: &[Complex]) -> SpiceResult<()> {
        assert_eq!(values.len(), self.width);
        self.rows += 1;
        for value in values {
            assert!(value.is_finite());
            for bits in [value.re.to_bits(), value.im.to_bits()] {
                self.digest = self.digest.rotate_left(5) ^ bits;
                self.digest = self.digest.wrapping_mul(0x9e37_79b9_7f4a_7c15);
            }
        }
        Ok(())
    }

    fn end(&mut self) -> SpiceResult<()> {
        Ok(())
    }
}

fn sweep(name: &str, deck: &str, repeats: u32) {
    let netlist = Parser::new()
        .parse_deck(&parse_deck_text(Path::new("spectral-sweep.cir"), deck))
        .unwrap();
    let config = RunConfig::from_netlist(&netlist).unwrap();
    let plan = config.plan_for(&netlist.analyses[0]).unwrap();
    let mut time = 0;
    let mut digest = None;
    let mut rows = 0;
    for _ in 0..repeats {
        let mut circuit = config.circuit(&netlist).unwrap();
        let mut output = Witness::default();
        let started = Instant::now();
        plan.run_into(&mut circuit, &config.context(), &mut output)
            .unwrap();
        time += started.elapsed().as_nanos();
        assert!(output.rows > 0);
        assert_eq!(*digest.get_or_insert(output.digest), output.digest);
        rows = output.rows;
    }
    println!(
        "spectral={name},repeats={repeats},rows={rows},ns={time},digest={:016x}",
        digest.unwrap()
    );
}

fn mesh(side: u32) -> String {
    let mut deck = String::from("RC mesh\nv1 in 0 dc 0 ac 1\nrdrive in n0 50\n");
    for row in 0..side {
        for col in 0..side {
            let index = row * side + col;
            writeln!(deck, "rg{index} n{index} 0 10k\nc{index} n{index} 0 100p").unwrap();
            if col + 1 < side {
                writeln!(deck, "rh{index} n{index} n{} 100", index + 1).unwrap();
            }
            if row + 1 < side {
                writeln!(deck, "rv{index} n{index} n{} 100", index + side).unwrap();
            }
        }
    }
    deck.push_str(".ac lin 401 1k 100meg\n.end\n");
    deck
}

fn line() -> String {
    let mut deck = String::from(
        "Frequency-dependent line\nv1 in 0 dc 0 ac 1\nrs in p 50\nt1 p 0 n0 0 z0=50 td=3n\n",
    );
    for index in 0..96 {
        writeln!(
            deck,
            "r{index} n{index} n{} 10\nc{index} n{index} 0 100p",
            index + 1
        )
        .unwrap();
    }
    deck.push_str("rl n96 0 50\n.ac lin 401 1k 100meg\n.end\n");
    deck
}

fn rf() -> String {
    let mut deck = String::from("RC multiport\n");
    for port in 1..=8 {
        writeln!(deck, "v{port} p{port} 0 dc 0 ac 0 portnum {port} z0 50\nr{port} p{port} mid 50\nc{port} p{port} 0 10p").unwrap();
    }
    deck.push_str("rload mid 0 50\n.sp lin 121 1k 1gig\n.end\n");
    deck
}

#[test]
#[ignore = "opt-in matched whole-path spectral throughput"]
fn spectral_sweeps() {
    sweep("mesh", &mesh(12), 3);
    sweep("line", &line(), 3);
    sweep(
        "hertz",
        "Hertz rebias\nv1 in 0 dc 2 ac 1\nb1 out 0 v=v(in)*(1+hertz/1meg)\nr1 out 0 1k\nc1 out 0 1n\n.ac lin 201 1k 1meg\n.end\n",
        5,
    );
    sweep("rf", &rf(), 3);
    sweep(
        "small",
        "RC candidate\nv1 in 0 dc 2 ac 1\nr1 in out 1k\nc1 out 0 1n\n.ac lin 201 1k 1meg\n.end\n",
        20,
    );
}

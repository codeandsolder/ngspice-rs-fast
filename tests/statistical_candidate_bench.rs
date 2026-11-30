//! Opt-in repeated statistical candidate preparation with independent lanes.
use std::fmt::Write as _;
use std::path::Path;
use std::time::{Duration, Instant};

use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::eval::{
    EvalBudget, FunctionScope, ParameterPlan, ParameterScopeId, ParameterScopeSpec, ParameterSlot,
};
use ngspice_rs::netlist::source::parse_deck_text;
use ngspice_rs::primitives::SpiceResult;

const SITES: usize = 128;
const SAMPLES: u32 = 1024;

fn fixture(density: bool) -> SpiceResult<(ParameterPlan, ParameterScopeId)> {
    let mut source = String::from("statistical candidate workload\n.param sampleid=0 offset=0\n");
    if density {
        source.push_str(".func law(s) {simetrix_stat_distribution2(9,1,s,0,0,0,.2");
        for point in -16_i32..=16 {
            write!(source, ",{point},{}", 17 - point.abs()).unwrap();
        }
        source.push_str(")}\n");
    } else {
        source.push_str(".func law(s) {simetrix_stat_unif(9,1,s,0,0,0,.2)}\n");
    }
    for site in 0..SITES {
        writeln!(source, ".param p{site}={{law(sampleid)+offset}}").unwrap();
    }
    source.push_str(".end\n");
    let deck = Parser::new().parse_deck(&parse_deck_text(
        Path::new("statistical-candidate-bench.cir"),
        &source,
    ))?;
    let mut budget = EvalBudget::default();
    let functions = FunctionScope::for_netlist(&deck, &budget)?;
    let mut plan = ParameterPlan::new();
    let root = plan.add_scope(
        ParameterScopeSpec {
            parent: None,
            instance: None,
            functions: Some(functions),
            bindings: &[],
            cards: &deck.params,
            instance_overrides: false,
            tunables: &["sampleid", "offset"],
        },
        &mut budget,
    )?;
    Ok((plan, root))
}

fn run(
    plan: &ParameterPlan,
    slots: &[ParameterSlot],
    lanes: u32,
    varying_sample: bool,
) -> SpiceResult<(Duration, Vec<u64>)> {
    let start = Instant::now();
    let hashes = std::thread::scope(|scope| {
        let workers = (0..lanes)
            .map(|lane| {
                scope.spawn(move || -> SpiceResult<Vec<u64>> {
                    let mut session = plan.session();
                    let first = SAMPLES * lane / lanes + 1;
                    let end = SAMPLES * (lane + 1) / lanes;
                    let mut hashes = Vec::new();
                    for index in first..=end {
                        let sample = if varying_sample { f64::from(index) } else { 0. };
                        let offset = f64::from(index) * 0.0001;
                        assert_eq!(
                            session.update(&[sample, offset], &mut EvalBudget::default())?,
                            SITES
                        );
                        let digest = slots.iter().fold(0_u64, |digest, &slot| {
                            digest.rotate_left(7) ^ session.get_slot(slot).unwrap().to_bits()
                        });
                        hashes.push(digest);
                    }
                    Ok(hashes)
                })
            })
            .collect::<Vec<_>>();
        let mut hashes = Vec::new();
        for worker in workers {
            hashes.extend(worker.join().unwrap()?);
        }
        Ok::<_, ngspice_rs::primitives::SpiceError>(hashes)
    })?;
    Ok((start.elapsed(), hashes))
}

#[test]
#[ignore = "opt-in statistical candidate preparation timing"]
fn repeated_candidate_sampling() -> SpiceResult<()> {
    for density in [false, true] {
        let (plan, root) = fixture(density)?;
        let slots = (0..SITES)
            .map(|i| plan.slot(root, &format!("p{i}")).unwrap())
            .collect::<Vec<_>>();
        for varying_sample in [false, true] {
            let mut expected = None;
            for lanes in [1, 4] {
                let mut times = Vec::new();
                for _ in 0..3 {
                    let (elapsed, hashes) = run(&plan, &slots, lanes, varying_sample)?;
                    if let Some(expected) = &expected {
                        assert_eq!(&hashes, expected);
                    } else {
                        expected = Some(hashes);
                    }
                    times.push(elapsed);
                }
                times.sort_unstable();
                let digest = expected
                    .as_ref()
                    .unwrap()
                    .iter()
                    .fold(0_u64, |a, b| a.rotate_left(11) ^ b);
                println!(
                    "density={density} varying_sample={varying_sample} lanes={lanes} draws={} median_ms={:.3} digest={digest:016x}",
                    u64::from(SAMPLES) * SITES as u64,
                    times[1].as_secs_f64() * 1000.
                );
            }
        }
    }
    Ok(())
}

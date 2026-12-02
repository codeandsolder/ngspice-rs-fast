//! Coupled derivative-array physical terminal-current witnesses across BSIM generations.
use ngspice_rs::analysis::RunConfig;
use ngspice_rs::netlist::{Parser, source::parse_deck_text};
use std::path::Path;

#[test]
fn coupled_derivative_array_transient_uses_mos_physical_charge()
-> Result<(), ngspice_rs::primitives::SpiceError> {
    use ngspice_rs::devices::{Circuit, Limit, ModelContext, TransientTiming};
    use ngspice_rs::maths::Vector;
    fn close(actual: f64, expected: f64, absolute: f64, label: &str) {
        assert!(
            (actual - expected).abs()
                <= 2e-6f64.mul_add(actual.abs().max(expected.abs()), absolute),
            "{label}: actual {actual:e}, expected {expected:e}"
        );
    }

    for (level, cap) in [(8, 0), (8, 1), (8, 2), (8, 3), (54, 0), (54, 1), (54, 2)] {
        for (family, polarity) in [("nmos", 1.), ("pmos", -1.)] {
            for drain in [0.4, -0.4] {
                let initial = 1.2;
                let rate: f64 = 100.;
                let body = -0.7;
                let model = format!(
                    "m1 d g s b nch l=1u w=10u m=2 ad=10p as=12p pd=12u ps=14u\n.model nch {family} level={level} capmod={cap} cgdo=1n cgso=2n cgbo=1n"
                );
                let reference_deck = Parser::new().parse_deck(&parse_deck_text(
                    Path::new("mos-reference.cir"),
                    &format!("MOS physical reference\n{model}\n.end"),
                ))?;
                let mut reference = Circuit::from_netlist(&reference_deck)?;
                reference.finalize()?;
                let prepared = reference.prepare_run();
                let mut dae = prepared.prepare_physical_dae(
                    &ModelContext::default(),
                    TransientTiming::new(1e-6, 1e-3, 1e-6)?,
                )?;
                let rows = ["d", "g", "s", "b"].map(|name| {
                    reference
                        .unknowns()
                        .node_row(reference.nodes().get(name).unwrap())
                        .unwrap()
                });
                let scalar = |gate: f64| -> Result<Vector, ngspice_rs::primitives::SpiceError> {
                    let mut state = Vector::zeros(reference.unknown_count());
                    for (row, value) in rows.into_iter().zip([drain, gate, 0., body]) {
                        state.set(row, polarity * value)?;
                    }
                    Ok(state)
                };
                for method in ["gear", "trap"] {
                    let text = format!(
                        "MOS coupled derivative array\nvd d 0 {}\nvg g 0 PWL(0 {} 1m {})\nvs s 0 0\nvb b 0 {}\n{model}\nb1 first 0 v=1m*ddt(v(g))\nb2 out 0 v=1m*ddt(v(first))\nr1 out 0 1k\n.options method={method} reltol=1e-8 vntol=1n\n.tran 1u 20u 0 1u uic\n.end",
                        polarity * drain,
                        polarity * initial,
                        polarity * rate.mul_add(1e-3, initial),
                        polarity * body
                    );
                    let netlist = Parser::new()
                        .parse_deck(&parse_deck_text(Path::new("mos-coupled.cir"), &text))?;
                    let config = RunConfig::from_netlist(&netlist)?;
                    let mut c = config.circuit(&netlist)?;
                    let plot = config
                        .plan_for(&netlist.analyses[0])?
                        .run(&mut c, &config.context())?;
                    for i in 0..plot.point_count() {
                        let value = |name| plot.value(name, i).unwrap().re;
                        let time = value("time");
                        let gate = rate.mul_add(time, initial);
                        let sample = scalar(gate)?;
                        let residual = dae.evaluate(&sample, time, Limit::Right)?.residual.clone();
                        // Independent sampled charge derivative: not the
                        // Taylor derivative nor its analytic Jacobian.
                        let step = 1e-5;
                        let low = dae
                            .evaluate(&scalar(gate - step)?, time, Limit::Right)?
                            .charge
                            .clone();
                        let high = dae
                            .evaluate(&scalar(gate + step)?, time, Limit::Right)?
                            .charge
                            .clone();
                        for (row, source) in
                            rows.into_iter().zip(["i(vd)", "i(vg)", "i(vs)", "i(vb)"])
                        {
                            let displacement = (high.get(row).unwrap() - low.get(row).unwrap())
                                * rate
                                / (2. * step);
                            close(
                                value(source),
                                -residual.get(row).unwrap() - displacement,
                                1e-12,
                                source,
                            );
                        }
                        close(
                            value("v(first)"),
                            polarity * rate * 1e-3,
                            1e-10,
                            "first derivative",
                        );
                        close(value("v(out)"), 0., 1e-9, "second derivative");
                    }
                }
            }
        }
    }
    Ok(())
}

/// Exercise the branch-event machinery in a coupled derivative-array
/// transient, with a physical drain/source exchange in the middle of a
/// smooth forcing interval rather than at an independent source knot.
fn channel_reversal(
    level: i32,
    cap: i32,
    family: &str,
    polarity: f64,
    method: &str,
) -> anyhow::Result<()> {
    use ngspice_rs::devices::{Circuit, Limit, ModelContext, TransientTiming};
    use ngspice_rs::maths::Vector;

    let model = format!(
        "m1 d g s b nch l=1u w=10u m=2 ad=10p as=12p pd=12u ps=14u\n.model nch {family} level={level} capmod={cap} cgdo=1n cgso=2n cgbo=1n"
    );
    let deck = Parser::new().parse_deck(&parse_deck_text(
        Path::new("mos-reversal-reference.cir"),
        &format!("MOS reversal reference\n{model}\n.end"),
    ))?;
    let mut regions = reversal_regions(&deck, level, polarity)?;
    let mut reference = Circuit::from_netlist(&deck)?;
    reference.finalize()?;
    let prepared = reference.prepare_run();
    let mut dae = prepared.prepare_physical_dae(
        &ModelContext::default(),
        TransientTiming::new(1e-6, 40e-6, 1e-6)?,
    )?;
    let rows = ["d", "g", "s", "b"].map(|name| {
        reference
            .unknowns()
            .node_row(reference.nodes().get(name).unwrap())
            .unwrap()
    });
    let scalar = |drain: f64| -> Result<Vector, ngspice_rs::primitives::SpiceError> {
        let mut state = Vector::zeros(reference.unknown_count());
        for (row, value) in rows.into_iter().zip([drain, GATE, 0., BODY]) {
            state.set(row, polarity * value)?;
        }
        Ok(state)
    };

    let plot = reversal_plot(&model, polarity, method)?;
    let mut sides = [false; 2];
    let mut sampled_sides = [false; 2];
    for i in 0..plot.point_count() {
        let value = |name| plot.value(name, i).unwrap().re;
        let time = value("time");
        let nominal_drain = RATE.mul_add(time, INITIAL_DRAIN);
        let drain = polarity * (value("v(d)") - value("v(s)"));
        assert!((drain - nominal_drain).abs() <= 1e-9);
        sides[usize::from(drain >= 0.)] = true;
        let actual = ["i(vd)", "i(vg)", "i(vs)", "i(vb)"].map(value);
        let magnitude = actual.iter().map(|x| x.abs()).sum::<f64>();
        assert!(actual.iter().all(|v| v.is_finite()));
        assert!(actual.iter().sum::<f64>().abs() <= 1e-9f64.mul_add(magnitude, 1e-12));
        let point = dae.evaluate(&scalar(drain)?, time, Limit::Right)?;
        let residual = point.residual.clone();
        let charge = point.charge.clone();
        let capacitance = point.capacitance.clone();
        // Check the instantaneous physical current at every accepted
        // point. Additionally check independent charge differences where
        // the entire second-order stencil stays in the same executed
        // constitutive region. A finite difference crossing a physical
        // guard does not measure the local derivative.
        let sample = reversal_stencil(&mut dae, &scalar, &mut regions, drain, time)?;
        sampled_sides[usize::from(drain >= 0.)] |= sample.is_some();
        for (row, measured) in rows.into_iter().zip(actual) {
            let expected = (polarity * RATE)
                .mul_add(-capacitance.get(row, rows[0]), -residual.get(row).unwrap());
            let check = |expected: f64, witness: &str| {
                assert!(
                    (measured - expected).abs()
                        <= 2e-6f64.mul_add(measured.abs().max(expected.abs()), 1e-12),
                    "{witness}: level={level} cap={cap} p={polarity} {method} t={time:e} vds={drain:e} row={row}: {measured:e} vs {expected:e}"
                );
            };
            check(expected, "instantaneous physical Jacobian");
            if let Some((h, q1, q2)) = &sample {
                let q0 = charge.get(row).unwrap();
                let derivative = (4.0f64
                    .mul_add(q1.get(row).unwrap() - q0, -(q2.get(row).unwrap() - q0)))
                    / (2. * h);
                check(
                    RATE.mul_add(-derivative, -residual.get(row).unwrap()),
                    "independent charge difference",
                );
            }
        }
        assert!(((polarity * RATE).mul_add(-1e-3, value("v(first)"))).abs() <= 1e-9);
        assert!(value("v(out)").abs() <= 1e-8);
    }
    assert_eq!(sides, [true; 2]);
    assert_eq!(sampled_sides, [true; 2]);
    Ok(())
}

const GATE: f64 = 1.4;
const BODY: f64 = -0.5;
const INITIAL_DRAIN: f64 = -0.02;
const RATE: f64 = 2000.;

fn reversal_regions(
    deck: &ngspice_rs::netlist::ast::Netlist,
    level: i32,
    polarity: f64,
) -> anyhow::Result<impl FnMut(f64) -> anyhow::Result<Vec<(u16, bool)>> + use<>> {
    use model_kernel_api::taylor::{TaylorBuffer, TaylorInput};
    use ngspice_rs::devices::{ModelContext, ModelResolver, bsim3};
    // Inspect the producer's actual executed branch identities, rather
    // than guessing an interval from VDS alone. CAPMOD=1 has an additional
    // saturation boundary very close to the drain/source exchange.
    let bsim3 = if level == 8 {
        let resolver = ModelResolver::new(&deck.models)?;
        let instance = &deck.devices[0];
        let selection = resolver.resolve(instance)?.unwrap();
        Some(
            bsim3::model_parameters(&selection)?
                .physical_model(&ModelContext::default())?
                .compile_occurrence(instance, [11; 16])?,
        )
    } else {
        None
    };
    let mut trace_buffer = TaylorBuffer::new(4, 0)?;
    Ok(move |drain: f64| -> anyhow::Result<Vec<(u16, bool)>> {
        let mut point = trace_buffer.point();
        if let Some((artifact, prepared)) = &bsim3 {
            artifact.evaluate_taylor(
                prepared,
                TaylorInput {
                    order: 0,
                    coefficients: &[polarity * drain, polarity * GATE, 0., polarity * BODY],
                },
                &mut point,
            )?;
            Ok(point
                .guards
                .records()
                .iter()
                .map(|g| (g.site, g.selected))
                .collect())
        } else {
            Ok(Vec::new())
        }
    })
}

fn reversal_plot(
    model: &str,
    polarity: f64,
    method: &str,
) -> anyhow::Result<ngspice_rs::analysis::Plot> {
    let text = format!(
        "MOS reversal derivative array\nvd d 0 PWL(0 {} 40u {})\nvg g 0 {}\nvs s 0 0\nvb b 0 {}\n{model}\nb1 first 0 v=1m*ddt(v(d))\nb2 out 0 v=1m*ddt(v(first))\nr1 out 0 1k\n.options method={method} reltol=1e-8 vntol=1n\n.tran 1u 20u 0 1u uic\n.end",
        polarity * INITIAL_DRAIN,
        polarity * RATE.mul_add(40e-6, INITIAL_DRAIN),
        polarity * GATE,
        polarity * BODY,
    );
    let netlist =
        Parser::new().parse_deck(&parse_deck_text(Path::new("mos-reversal.cir"), &text))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut c = config.circuit(&netlist)?;
    let plot = config
        .plan_for(&netlist.analyses[0])?
        .run(&mut c, &config.context())?;
    Ok(plot)
}

fn reversal_stencil(
    dae: &mut ngspice_rs::devices::physical_dae::PhysicalDae<'_, '_>,
    scalar: &impl Fn(f64) -> Result<ngspice_rs::maths::Vector, ngspice_rs::primitives::SpiceError>,
    regions: &mut impl FnMut(f64) -> anyhow::Result<Vec<(u16, bool)>>,
    drain: f64,
    time: f64,
) -> anyhow::Result<Option<(f64, ngspice_rs::maths::Vector, ngspice_rs::maths::Vector)>> {
    use ngspice_rs::devices::Limit;
    let base_region = regions(drain)?;
    // The native orientation predicate is VDS < 0, not its sign bit:
    // negative zero belongs to the forward branch as well.
    let reverse = drain < 0.;
    let h = if reverse { -1e-5 } else { 1e-5 };
    for h in [h, -h] {
        let first = drain + h;
        let second = 2.0f64.mul_add(h, drain);
        if (first < 0.) == reverse
            && (second < 0.) == reverse
            && regions(first)? == base_region
            && regions(second)? == base_region
        {
            let q1 = dae
                .evaluate(&scalar(first)?, time, Limit::Right)?
                .charge
                .clone();
            let q2 = dae
                .evaluate(&scalar(second)?, time, Limit::Right)?
                .charge
                .clone();
            return Ok(Some((h, q1, q2)));
        }
    }
    Ok(None)
}

macro_rules! reversal_cases {
    ($name:ident, $level:expr, $cap:expr, $family:literal, $polarity:expr) => {
        #[test]
        fn $name() -> anyhow::Result<()> {
            for method in ["gear", "trap"] {
                channel_reversal($level, $cap, $family, $polarity, method)?;
            }
            Ok(())
        }
    };
}

reversal_cases!(reversal_l8_nmos_cap0, 8, 0, "nmos", 1.);
reversal_cases!(reversal_l8_pmos_cap0, 8, 0, "pmos", -1.);
reversal_cases!(reversal_l8_nmos_cap1, 8, 1, "nmos", 1.);
reversal_cases!(reversal_l8_pmos_cap1, 8, 1, "pmos", -1.);
reversal_cases!(reversal_l8_nmos_cap2, 8, 2, "nmos", 1.);
reversal_cases!(reversal_l8_pmos_cap2, 8, 2, "pmos", -1.);
reversal_cases!(reversal_l8_nmos_cap3, 8, 3, "nmos", 1.);
reversal_cases!(reversal_l8_pmos_cap3, 8, 3, "pmos", -1.);
reversal_cases!(reversal_l54_nmos_cap0, 54, 0, "nmos", 1.);
reversal_cases!(reversal_l54_pmos_cap0, 54, 0, "pmos", -1.);
reversal_cases!(reversal_l54_nmos_cap1, 54, 1, "nmos", 1.);
reversal_cases!(reversal_l54_pmos_cap1, 54, 1, "pmos", -1.);
reversal_cases!(reversal_l54_nmos_cap2, 54, 2, "nmos", 1.);
reversal_cases!(reversal_l54_pmos_cap2, 54, 2, "pmos", -1.);

#[path = "support/bsim_physical.rs"]
pub(crate) mod bsim_physical;

fn native_bsim3_germ(family: &str, polarity: f64, cap: i32) -> anyhow::Result<()> {
    use ngspice_rs::devices::{Circuit, ModelContext};
    for (resistance, bulk) in [(0, "b"), (25, "b"), (25, "s")] {
        let text = format!(
            "BSIM3 physical terminal incidence\nm1 d g s {bulk} nch l=1u w=10u m=3 nrd=2 nrs=3 ad=10p as=12p pd=12u ps=14u\n.model nch {family} level=8 capmod={cap} rsh={resistance} cgdo=1n cgso=2n cgbo=1n\n.end"
        );
        let deck =
            Parser::new().parse_deck(&parse_deck_text(Path::new("bsim3-physical.cir"), &text))?;
        let mut circuit = Circuit::from_netlist(&deck)?;
        circuit.finalize()?;
        bsim_physical::verify_germ(&circuit, &ModelContext::default(), polarity)?;
    }
    Ok(())
}

macro_rules! germ_cases {
    ($name:ident, $family:literal, $polarity:expr, $cap:expr) => {
        #[test]
        fn $name() -> anyhow::Result<()> {
            native_bsim3_germ($family, $polarity, $cap)
        }
    };
}

germ_cases!(germ_l8_nmos_cap0, "nmos", 1., 0);
germ_cases!(germ_l8_pmos_cap0, "pmos", -1., 0);
germ_cases!(germ_l8_nmos_cap1, "nmos", 1., 1);
germ_cases!(germ_l8_pmos_cap1, "pmos", -1., 1);
germ_cases!(germ_l8_nmos_cap2, "nmos", 1., 2);
germ_cases!(germ_l8_pmos_cap2, "pmos", -1., 2);
germ_cases!(germ_l8_nmos_cap3, "nmos", 1., 3);
germ_cases!(germ_l8_pmos_cap3, "pmos", -1., 3);

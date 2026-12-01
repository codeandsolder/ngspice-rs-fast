//! Native v3.0 source binding and independent ngspice-47 circuit comparisons.
use std::path::Path;

use ngspice_rs::analysis::{
    AnalysisInput, Plot, RunConfig, optimization::parameters::CircuitParameterPlan,
};
use ngspice_rs::devices::{Circuit, Limit, ModelContext, TransientTiming};
use ngspice_rs::maths::Vector;
use ngspice_rs::netlist::{Parser, ast::Netlist, eval::EvalBudget, source::parse_deck_text};
use ngspice_rs::primitives::{AnalysisKind, Complex, SpiceResult};

fn parse(text: &str) -> SpiceResult<Netlist> {
    Parser::new().parse_deck(&parse_deck_text(Path::new("native-v0.cir"), text))
}

fn run(text: &str) -> SpiceResult<Vec<Plot>> {
    let netlist = parse(text)?;
    let config = RunConfig::from_netlist(&netlist)?;
    let plan = config.plan_for(&netlist.analyses[0])?;
    plan.run_plots(&mut config.circuit(&netlist)?, &config.context())
}

fn value(plot: &Plot, name: &str, index: usize) -> Complex {
    plot.value(name, index)
        .unwrap_or_else(|| panic!("missing {name}"))
}

fn close(got: f64, expected: f64, rel: f64, abs: f64, label: &str, row: &str) {
    assert!(
        (got - expected).abs() <= rel.mul_add(got.abs().max(expected.abs()), abs),
        "{label}: {got:.17e} != {expected:.17e}; {row}"
    );
}

struct Case {
    sign: f64,
    orientation: f64,
    squares: i32,
    capmod: i32,
    nqs: i32,
    noimod: i32,
    temp: f64,
}

impl Case {
    fn parse(fields: &mut std::str::SplitWhitespace<'_>) -> anyhow::Result<Self> {
        fn next<T: std::str::FromStr>(
            fields: &mut std::str::SplitWhitespace<'_>,
        ) -> anyhow::Result<T>
        where
            T::Err: std::error::Error + Send + Sync + 'static,
        {
            Ok(fields
                .next()
                .ok_or_else(|| anyhow::anyhow!("missing case field"))?
                .parse()?)
        }
        Ok(Self {
            sign: next(fields)?,
            orientation: next(fields)?,
            squares: next(fields)?,
            capmod: next(fields)?,
            nqs: next(fields)?,
            noimod: next(fields)?,
            temp: next(fields)?,
        })
    }
    fn deck(&self, analysis: &str) -> String {
        let Self {
            sign,
            orientation,
            squares,
            capmod,
            nqs,
            noimod,
            temp,
        } = self;
        let family = if *sign > 0. { "nmos" } else { "pmos" };
        let common = 0.4;
        format!(
            "Native BSIM3 v3.0 reference\n\
            vd supply 0 {}\nvg g 0 dc {} ac 1\nvb b 0 {}\nvs s 0 {common}\n\
            rl supply d 2k\n\
            m1 d g s b mm l=1u w=5u m=2 ad=2p as=3p pd=7u ps=9u nrd={squares} nrs={squares}\n\
            .model mm {family} level=8 version=3.0 capmod={capmod} nqsmod={nqs} noimod={noimod} vth0={} k1=.5 k2=-.02 tox=8n rsh=25 cgso=3e-10 cgdo=2e-10 cj=1m cjsw=1e-10 alpha0=0 js=0 elm=0\n\
            .options temp={temp} tnom=27 reltol=1e-9 abstol=1e-15 vntol=1e-12 gmin=0\n{analysis}\n.end\n",
            common + 1.2 * sign * orientation,
            common + 1.5 * sign,
            common - 0.25 * sign,
            0.6 * sign
        )
    }
}

#[test]
fn native_dc_ac_and_noise() -> anyhow::Result<()> {
    let mut count = 0;
    for row in include_str!("fixtures/native_bsim3v0/circuit.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
    {
        let mut fields = row.split_whitespace();
        let case = Case::parse(&mut fields)?;
        let references = fields
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        assert_eq!(references.len(), 5);
        let plots = run(&case.deck(".op")).map_err(|error| anyhow::anyhow!("{row}: {error}"))?;
        for (index, name) in ["v(d)", "i(vd)"].into_iter().enumerate() {
            close(
                value(&plots[0], name, 0).re,
                references[index],
                2e-6,
                1e-15,
                name,
                row,
            );
        }
        let plots = run(&case.deck(".ac lin 1 1meg 1meg"))?;
        let gain = value(&plots[0], "v(d)", 0);
        close(gain.re, references[2], 1e-5, 1e-9, "AC real", row);
        close(gain.im, references[3], 1e-5, 1e-9, "AC imaginary", row);
        let plots = run(&case.deck(".noise v(d) vg lin 1 1meg 1meg"))?;
        close(
            value(&plots[0], "onoise_spectrum", 0).re,
            references[4],
            2e-5,
            1e-18,
            "noise",
            row,
        );
        count += 1;
    }
    assert_eq!(count, 96);
    Ok(())
}

#[test]
fn source_selection_and_hidden_coordinates() -> SpiceResult<()> {
    for level in [8, 49] {
        for (nrd, nrs, nqs) in [(0, 0, 0), (2, 0, 0), (0, 3, 1), (2, 3, 1)] {
            let text = format!(
                "v0 topology\n m1 d g s s mm nrd={nrd} nrs={nrs}\n.model mm nmos level={level} version=3.0.1 version=3.3.0 rsh=20 nqsmod={nqs} l=1u w=2u m=7\n.end\n"
            );
            let circuit = Circuit::from_netlist(&parse(&text)?)?;
            let device = circuit.device("m1").unwrap();
            let width = 4 + usize::from(nrd != 0) + usize::from(nrs != 0) + usize::from(nqs != 0);
            assert_eq!(device.terminals().len(), width);
            assert_eq!(device.external_terminals().len(), 4);
            assert_eq!(
                device.external_terminals()[2],
                device.external_terminals()[3]
            );
            assert_eq!(device.state_count(), 2 * width);
            assert_eq!(
                device.c_device_type(),
                ngspice_rs::devices::setup::CDeviceType::Bsim
            );
        }
    }
    Ok(())
}

#[test]
fn candidate_square_changes_rebuild_topology() -> SpiceResult<()> {
    let source = parse(
        "topology rebinding\n.param squares=2\nvd d 0 1\nvg g 0 1.5\nm1 d g 0 0 mm l=1u w=5u nrd={squares} nrs={squares}\n.model mm nmos level=8 version=3.0 rsh=25 nqsmod=1\n.end\n",
    )?;
    let plan = CircuitParameterPlan::new(source, &["squares"])?;
    let mut candidate = plan.session()?;
    let op = AnalysisInput::new(AnalysisKind::OperatingPoint).resolve()?;
    let mut first = None;
    for squares in [2., 0., 2.] {
        candidate.update(&[squares], &mut EvalBudget::default())?;
        let context = candidate.analysis_context();
        let circuit = candidate.circuit_mut();
        let device = circuit.device("m1").unwrap();
        assert_eq!(device.terminals().len(), 5 + 2 * usize::from(squares > 0.));
        let current = value(&op.run(circuit, &context)?, "i(vd)", 0).re;
        if squares > 0. {
            if let Some(expected) = first {
                assert_eq!(current.to_bits(), expected);
            } else {
                first = Some(current.to_bits());
            }
        }
        assert!(current.is_finite());
    }
    Ok(())
}

#[test]
fn physical_taylor_retains_signed_hidden_storage_and_conservation() -> SpiceResult<()> {
    for (family, sign) in [("nmos", 1.), ("pmos", -1.)] {
        for (nrd, nrs, nqs) in [(0, 0, 0), (2, 0, 0), (0, 3, 1), (2, 3, 1)] {
            let text = format!(
                "physical v0\nm1 d g s b mm l=1u w=5u m=2 nrd={nrd} nrs={nrs}\n.model mm {family} level=8 version=3.0 nqsmod={nqs} rsh=25 capmod=2\n.end\n"
            );
            let circuit = Circuit::from_netlist(&parse(&text)?)?;
            let prepared = circuit.prepare_run();
            let model = ModelContext::default();
            let dae =
                prepared.prepare_physical_dae(&model, TransientTiming::new(1e-9, 1e-6, 1e-9)?)?;
            let device = circuit.device("m1").unwrap();
            let rows = device
                .terminals()
                .iter()
                .map(|&node| circuit.unknowns().node_row(node).unwrap())
                .collect::<Vec<_>>();
            assert_eq!(dae.unknown_count(), circuit.unknown_count());
            let mut germ = vec![Vector::zeros(dae.unknown_count()); 3];
            for (index, &row) in rows.iter().enumerate() {
                let base = [0.6, 1.8, 0.4, 0.2, 0.59, 0.41, 0.0][index];
                germ[0].set(
                    row,
                    if nqs != 0 && index + 1 == rows.len() {
                        -1e-6
                    } else {
                        base * sign
                    },
                )?;
                germ[1].set(
                    row,
                    if nqs != 0 && index + 1 == rows.len() {
                        1e-7
                    } else {
                        0.01 * sign
                    },
                )?;
            }
            let point = dae.evaluate_taylor(&germ, 0., 1e-9, Limit::Right)?;
            let electrical = &rows[..rows.len() - usize::from(nqs != 0)];
            for order in 0..3 {
                close(
                    electrical
                        .iter()
                        .map(|&row| point.residual[order].get(row).unwrap())
                        .sum(),
                    0.,
                    0.,
                    1e-15,
                    "KCL",
                    &text,
                );
                close(
                    electrical
                        .iter()
                        .map(|&row| point.charge[order].get(row).unwrap())
                        .sum(),
                    0.,
                    0.,
                    1e-23,
                    "charge",
                    &text,
                );
            }
            if nqs != 0 {
                let hidden = *rows.last().unwrap();
                assert_ne!(point.capacitance[0].get(hidden, hidden), 0.);
                assert_ne!(point.conductance[0].get(hidden, hidden), 0.);
            }
        }
    }
    Ok(())
}

#[test]
fn native_loaded_transient_trajectories() -> anyhow::Result<()> {
    use model_compact_intrinsic::bsim3v0::NQS_STATE_SCALE;
    let rows = include_str!("fixtures/native_bsim3v0/transient.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 384);
    for group in rows.as_chunks::<8>().0 {
        let case = Case::parse(&mut group[0].split_whitespace())?;
        let sign = case.sign;
        let deck = case
            .deck(".tran 0.0625p 2.1n 0 0.0625p")
            .replace(
                &format!("vg g 0 dc {} ac 1", 0.4 + 1.5 * sign),
                &format!("vg g 0 sin({} {} 500meg)", 0.4 + 1.5 * sign, 0.2 * sign),
            )
            .replace(
                "reltol=1e-9 abstol=1e-15 vntol=1e-12",
                "reltol=1e-7 abstol=1e-14 vntol=1e-10",
            );
        let plots = run(&deck).map_err(|error| anyhow::anyhow!("{}: {error}", group[0]))?;
        let plot = &plots[0];
        let times = plot
            .column("time")
            .ok_or_else(|| anyhow::anyhow!("transient time"))?
            .iter()
            .map(|value| value.re)
            .collect::<Vec<_>>();
        let names = [
            "v(d)",
            "v(m1#prepared_drain_prime)",
            "v(m1#prepared_source_prime)",
            "i(vd)",
            "i(vg)",
            "i(vs)",
            "i(vb)",
            "v(m1#prepared_charge_deficit)",
        ];
        for row in group {
            let expected = row
                .split_whitespace()
                .skip(7)
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(expected.len(), if case.nqs == 1 { 9 } else { 8 });
            let time = expected[0];
            let right = times.partition_point(|&sample| sample < time);
            assert!(
                right > 0 && right < times.len(),
                "{time:e} outside transient grid"
            );
            let left = right - 1;
            let fraction = (time - times[left]) / (times[right] - times[left]);
            for (index, (name, &reference)) in names.into_iter().zip(&expected[1..]).enumerate() {
                let a = value(plot, name, left).re;
                let b = value(plot, name, right).re;
                let actual = fraction.mul_add(b - a, a);
                let (actual, absolute) = match index {
                    0..=2 => (actual, 1e-8),
                    3..=6 => (actual, 1e-12),
                    _ => (actual * NQS_STATE_SCALE, 1e-21),
                };
                close(actual, reference, 2e-5, absolute, name, row);
            }
        }
    }
    Ok(())
}

#[test]
fn explicit_initial_conditions_and_rejected_history() -> SpiceResult<()> {
    use ngspice_rs::devices::{AnalysisMode, LoadRequest, StateHistory, TrialState};
    use ngspice_rs::maths::{
        Coefficients, IntegrationMethod, SparseMatrix, StepHistory, integrator::DEFAULT_XMU,
    };

    for (family, sign) in [("nmos", 1.), ("pmos", -1.)] {
        for off in [false, true] {
            let text = format!(
                "initial v0\nm1 d g s b mm l=1u w=5u nrd=2 nrs=3 ic=({},{},{}) {}\n.model mm {family} level=8 version=3.0 nqsmod=1 rsh=25 capmod=2\n.end\n",
                0.2 * sign,
                0.9 * sign,
                -0.1 * sign,
                if off { "off" } else { "" }
            );
            let circuit = Circuit::from_netlist(&parse(&text)?)?;
            let device = circuit.device("m1").unwrap();
            let rows = device
                .terminals()
                .iter()
                .map(|&node| circuit.unknowns().node_row(node).unwrap())
                .collect::<Vec<_>>();
            assert_eq!(rows.len(), 7);
            let mut raw = Vector::zeros(circuit.unknown_count());
            for (&row, voltage) in rows.iter().zip([0.6, 1.8, 0.4, 0.2, 0.59, 0.41, 1e-6]) {
                raw.set(row, voltage * sign)?;
            }
            let mut projected = raw.clone();
            let s = raw.get(rows[5]).unwrap();
            for (&row, delta) in [rows[4], rows[1], rows[3]].iter().zip([0.2, 0.9, -0.1]) {
                projected.set(row, if off { s } else { s + delta * sign })?;
            }
            projected.set(rows[6], 0.)?;
            let model = ModelContext::default();
            let load = |history: &StateHistory,
                        solution: &Vector,
                        mut trial: TrialState,
                        integration: Option<&Coefficients>|
             -> SpiceResult<TrialState> {
                let mode = integration.map_or(AnalysisMode::OperatingPoint, |coeff| {
                    AnalysisMode::Transient {
                        time: coeff.dt(),
                        dt: coeff.dt(),
                    }
                });
                let mut matrix =
                    SparseMatrix::new(circuit.unknown_count(), circuit.unknown_count());
                let mut rhs = Vector::zeros(circuit.unknown_count());
                circuit.load(
                    &LoadRequest {
                        mode,
                        solution,
                        model_context: &model,
                        integration,
                        history,
                        forcing: None,
                    },
                    &mut matrix,
                    &mut rhs,
                    &mut trial,
                )?;
                Ok(trial)
            };
            let mut history = circuit.state_history()?;
            let initial = load(
                &history,
                &raw,
                history.trial().with_initial_conditions(true).with_uic(true),
                None,
            )?;
            let exact = load(&history, &projected, history.trial(), None)?;
            assert_eq!(initial.values(), exact.values(), "{text}");
            circuit.accept_point(&projected, None, &mut history, initial)?;
            let baseline = history.accepted(1).unwrap().to_vec();
            let coeff =
                StepHistory::new().trial(IntegrationMethod::Trapezoidal, 1, 1e-12, DEFAULT_XMU)?;
            let failed = load(&history, &raw, history.trial(), Some(&coeff))?;
            assert_ne!(failed.values(), baseline);
            assert_eq!(history.accepted(1).unwrap(), baseline);
            drop(failed);
            let exact_retry = load(&history, &raw, history.trial(), Some(&coeff))?;
            let another_retry = load(&history, &raw, history.trial(), Some(&coeff))?;
            assert_eq!(exact_retry.values(), another_retry.values());
            circuit.accept_point(&raw, Some(coeff.dt()), &mut history, exact_retry)?;
            assert_eq!(history.accepted(1).unwrap(), another_retry.values());
            assert_eq!(history.accepted(2).unwrap(), baseline);
        }
    }
    Ok(())
}

//! Source cards -> producer recipes -> native solver, without reconstructing a model.
use std::fs;

use model_kernel_api::PointBuffer;
use model_prepare_mos::HspiceMosCandidateContext;
use ngspice_rs::analysis::{
    AnalysisInput, Plot, RunConfig, optimization::parameters::CircuitParameterPlan,
};
use ngspice_rs::devices::{Circuit, subckt::PreparedDeclarations};
use ngspice_rs::netlist::{
    Parser,
    ast::Netlist,
    eval::{EvalBudget, ParamScope},
    parse_parameter_expression,
};
use ngspice_rs::primitives::{AnalysisKind, Complex};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, ModelTarget, Options, PreparedBundle, Request, SourceInput, prepare,
};

fn produce(body: &str) -> anyhow::Result<(PreparedBundle, Netlist)> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, format!("prepared BSIM3 source\n{body}\n.end\n"))?;
    let bundle = prepare(
        &Request {
            format: InputFormat::HspiceDeck,
            input: SourceInput::File(root),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    for artifact in bundle.artifacts() {
        fs::write(dir.path().join(&artifact.filename), &artifact.bytes)?;
    }
    let netlist = Parser::new().parse_file(dir.path().join(&bundle.primary.filename))?;
    Ok((bundle, netlist))
}

fn declarations(bundle: &PreparedBundle) -> PreparedDeclarations<'_> {
    PreparedDeclarations {
        waveforms: &bundle.waveforms,
        pwl_resistors: &bundle.pwl_resistors,
        bsim3: Some(&bundle.bsim3),
        bsim4: Some(&bundle.bsim4),
    }
}

fn solve(
    circuit: &mut Circuit,
    config: &RunConfig,
    kind: AnalysisKind,
    arguments: &[&str],
) -> anyhow::Result<Plot> {
    Ok(config
        .plan(AnalysisInput::with_arguments(
            kind,
            arguments.iter().copied(),
        ))?
        .run(circuit, &config.context())?)
}

fn close(a: f64, b: f64, relative: f64, absolute: f64, what: &str) {
    assert!(
        a.is_finite()
            && b.is_finite()
            && (a - b).abs() <= relative.mul_add(a.abs().max(b.abs()), absolute),
        "{what}: {a:e} != {b:e}"
    );
}

fn model(family: &str, sign: f64, acm: i32) -> String {
    format!(
        ".model nn {family} LEVEL=53 VERSION=3.3 ACM={acm} TNOM=27 RSH=25 VTH0={} K1=0.5 K2=-0.02 TOX=8n ALPHA0=1e-8 BETA0=0.1 CGSO=3e-10 CGDO=2e-10 JS=1e-4 CJ=5e-4 CJSW=1e-10 CJSWG=2e-10",
        sign * 0.6
    )
}

#[test]
fn physical_occurrence_currents_and_admittance_match_the_producer_at_solved_nodes()
-> anyhow::Result<()> {
    for (family, sign) in [("NMOS", 1.), ("PMOS", -1.)] {
        for (acm, nrd, nrs) in [(10, 2., 3.), (10, 0., 0.), (0, 0., 0.), (12, 2., 3.)] {
            for reverse in [false, true] {
                let (vd, vg, vs, vb) = if reverse {
                    (-0.2 * sign, 1.4 * sign, 0.3 * sign, -0.5 * sign)
                } else {
                    (0.8 * sign, 1.4 * sign, 0.1 * sign, -0.2 * sign)
                };
                let body = format!(
                    "vd d 0 dc {vd} ac 1\nvg g 0 dc {vg} ac 0.3\nvs s 0 dc {vs} ac 0.2\nvb b 0 dc {vb} ac -0.1\nM1 d g s b nn L=1u W=5u M=2 AD=2p AS=3p PD=7u PS=9u NRD={nrd} NRS={nrs} DTEMP=15\n{}\n.option temp=50 tnom=27 reltol=1e-8",
                    model(family, sign, acm)
                );
                let (bundle, netlist) = produce(&body)?;
                let config = RunConfig::from_netlist(&netlist)?;
                assert!(config.circuit(&netlist).is_err());
                let mut circuit = config.prepared_circuit(&netlist, declarations(&bundle))?;
                let scope = ParamScope::for_netlist(&netlist)?;
                let context = config.context().model_context();
                let mut budget = EvalBudget::default();
                let mut artifacts = bundle.bsim3.compile_bsim3_candidate(
                    HspiceMosCandidateContext {
                        temperature_k: context.temperature + 273.15,
                        nominal_temperature_k: context.nominal_temperature + 273.15,
                        gmin: context.gmin,
                        fingerprint: [42; 16],
                    },
                    |raw| {
                        Ok(scope.evaluate(
                            &parse_parameter_expression(
                                raw.trim_matches(|c| c == '{' || c == '}'),
                                &netlist.location,
                            )?,
                            &mut budget,
                        )?)
                    },
                )?;
                let (_, artifact) = artifacts.pop_first().unwrap().1;
                let metadata = artifact.artifact.metadata(&artifact.prepared)?;
                let nodes = circuit
                    .device("m1")
                    .unwrap()
                    .terminals()
                    .iter()
                    .map(|node| circuit.nodes().node(*node).unwrap().name.clone())
                    .collect::<Vec<_>>();
                assert_eq!(nodes.len(), artifact.artifact.descriptor().equations.len());
                assert_eq!(circuit.device("m1").unwrap().state_count(), 28);
                assert_eq!(
                    metadata.intrinsic_rows[0] != 0,
                    nodes.iter().any(|name| name.ends_with("#drain"))
                );
                assert_eq!(
                    metadata.intrinsic_rows[2] != 2,
                    nodes.iter().any(|name| name.ends_with("#source"))
                );
                let op = solve(&mut circuit, &config, AnalysisKind::OperatingPoint, &[])?;
                let voltage = nodes
                    .iter()
                    .map(|name| op.value(&format!("v({name})"), 0).unwrap().re)
                    .collect::<Vec<_>>();
                let mut buffer = PointBuffer::new(artifact.artifact.descriptor())?;
                let mut point = buffer.point();
                artifact
                    .artifact
                    .evaluate(&artifact.prepared, &voltage, &mut point)?;
                for (i, name) in ["vd", "vg", "vs", "vb"].into_iter().enumerate() {
                    close(
                        -op.value(&format!("i({name})"), 0).unwrap().re,
                        point.current[i],
                        1e-7,
                        1e-12,
                        "DC terminal incidence",
                    );
                }
                for current in &point.current[4..] {
                    close(*current, 0., 0., 1e-12, "DC internal KCL");
                }
                let ac = solve(
                    &mut circuit,
                    &config,
                    AnalysisKind::Ac,
                    &["lin", "3", "1meg", "3meg"],
                )?;
                for index in 0..ac.point_count() {
                    let omega = std::f64::consts::TAU * ac.value("frequency", index).unwrap().re;
                    let v = nodes
                        .iter()
                        .map(|name| ac.value(&format!("v({name})"), index).unwrap())
                        .collect::<Vec<_>>();
                    for row in 0..nodes.len() {
                        let expected =
                            v.iter()
                                .enumerate()
                                .fold(Complex::ZERO, |sum, (col, voltage)| {
                                    sum + Complex::new(
                                        point.conductance[row * nodes.len() + col],
                                        omega * point.capacitance[row * nodes.len() + col],
                                    ) * *voltage
                                });
                        let actual = ["vd", "vg", "vs", "vb"]
                            .get(row)
                            .map_or(Complex::ZERO, |name| {
                                -ac.value(&format!("i({name})"), index).unwrap()
                            });
                        close(actual.re, expected.re, 1e-6, 1e-12, "AC real incidence");
                        close(
                            actual.im,
                            expected.im,
                            1e-6,
                            1e-12,
                            "AC imaginary incidence",
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn lexical_binning_candidates_rebind_and_reject_invalid_width_transactionally() -> anyhow::Result<()>
{
    let body = ".param width=3u\n.model n.1 nmos level=53 version=3.3 lmin=1u lmax=2u wmin=1u wmax=5u vth0=.5 wmlt=2 rsh=0\n.model n.2 nmos level=53 version=3.3 lmin=1u lmax=2u wmin=5u wmax=10u vth0=.8 wmlt=.5 rsh=25\nM1 d g s s n L=1u W={width} AD=0 NRD=1 NRS=2 DTEMP=10\nVd d 0 1\nVg g 0 1.4\nVs s 0 0";
    let (bundle, netlist) = produce(body)?;
    let plan = CircuitParameterPlan::with_declarations(netlist, &["width"], declarations(&bundle))?;
    let mut session = plan.session()?;
    let mut baseline = None;
    for (width, terminals) in [(3e-6, 4), (5e-6, 6), (9e-6, 6), (3e-6, 4)] {
        session.update(&[width], &mut EvalBudget::default())?;
        let ctx = session.analysis_context();
        let circuit = session.circuit_mut();
        assert_eq!(circuit.device("m1").unwrap().terminals().len(), terminals);
        let op = AnalysisInput::new(AnalysisKind::OperatingPoint)
            .resolve()?
            .run(circuit, &ctx)?;
        let id = op.value("i(vd)", 0).unwrap().re;
        assert!(id < 0.);
        if terminals == 4 {
            let first = *baseline.get_or_insert(id);
            close(id, first, 1e-12, 1e-18, "A/B/A candidate");
        }
    }
    assert!(
        session
            .update(&[10e-6], &mut EvalBudget::default())
            .is_err()
    );
    assert_eq!(
        session
            .circuit_mut()
            .device("m1")
            .unwrap()
            .terminals()
            .len(),
        4
    );
    Ok(())
}

#[test]
fn marker_mismatches_and_unqualified_noise_are_explicit_errors() -> anyhow::Result<()> {
    let (bundle, netlist) = produce(&format!(
        "vd d 0 1\nvg g 0 dc 1.4 ac 1\nm1 d g 0 0 nn l=1u w=5u\n{}",
        model("NMOS", 1., 10)
    ))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut bad = bundle.bsim3.clone();
    bad.occurrences.values_mut().next().unwrap().instance_name = "other".into();
    assert!(
        config
            .prepared_circuit(
                &netlist,
                PreparedDeclarations {
                    bsim3: Some(&bad),
                    ..declarations(&bundle)
                }
            )
            .is_err()
    );
    let mut bad = bundle.bsim3.clone();
    bad.occurrences.clear();
    assert!(
        config
            .prepared_circuit(
                &netlist,
                PreparedDeclarations {
                    bsim3: Some(&bad),
                    ..declarations(&bundle)
                }
            )
            .is_err()
    );
    let mut bad = netlist.clone();
    let instance = bad.devices.iter_mut().find(|i| i.name == "m1").unwrap();
    instance
        .parameters
        .push(ngspice_rs::netlist::ast::ParameterAssignment {
            name: "w".into(),
            value: "9u".into(),
            kind: ngspice_rs::netlist::ast::ParameterKind::Scalar,
            location: instance.location.clone(),
        });
    assert!(
        config
            .prepared_circuit(&bad, declarations(&bundle))
            .is_err()
    );
    let mut circuit = config.prepared_circuit(&netlist, declarations(&bundle))?;
    assert!(
        solve(
            &mut circuit,
            &config,
            AnalysisKind::Noise,
            &["v(d)", "vg", "lin", "1", "1k", "1k"]
        )
        .is_err()
    );
    Ok(())
}

#[test]
fn source_local_temperature_and_width_scale_match_equivalent_explicit_cards() -> anyhow::Result<()>
{
    let core = "vd d 0 dc .8 ac .5\nvg g 0 dc 1.4 ac 1\nvs s 0 0\nvb b 0 -.2\n";
    let model = model("NMOS", 1., 10);
    let (local, ln) = produce(&format!(
        "{core}M1 d g s b nn L=1u W=2.5u M=2 NRD=1 NRS=2 DTEMP=15\n{model} WMLT=2\n.option temp=35 tnom=27"
    ))?;
    let (explicit, en) = produce(&format!(
        "{core}M1 d g s b nn L=1u W=5u M=2 NRD=1 NRS=2\n{model}\n.option temp=50 tnom=27"
    ))?;
    let lc = RunConfig::from_netlist(&ln)?;
    let ec = RunConfig::from_netlist(&en)?;
    let mut l = lc.prepared_circuit(&ln, declarations(&local))?;
    let mut e = ec.prepared_circuit(&en, declarations(&explicit))?;
    for (kind, args) in [
        (AnalysisKind::OperatingPoint, vec![]),
        (AnalysisKind::Ac, vec!["lin", "5", "1k", "1meg"]),
    ] {
        let a = solve(&mut l, &lc, kind, &args)?;
        let b = solve(&mut e, &ec, kind, &args)?;
        assert_eq!(a.point_count(), b.point_count());
        for idx in 0..a.point_count() {
            for name in ["i(vd)", "i(vg)", "i(vs)", "i(vb)"] {
                let x = a.value(name, idx).unwrap();
                let y = b.value(name, idx).unwrap();
                close(x.re, y.re, 1e-8, 1e-13, name);
                close(x.im, y.im, 1e-8, 1e-13, name);
            }
        }
    }
    Ok(())
}

#[test]
fn ambient_changes_reprepare_existing_artifacts_and_transient_histories() -> anyhow::Result<()> {
    let core =
        "vd d 0 .8\nvg g 0 pwl(0 .8 10n .8 40n 1.4 80n 1.4 110n .8 150n .8)\nvs s 0 0\nvb b 0 -.2";
    let (bundle, netlist) = produce(&format!(
        "{core}\nM1 d g s b nn L=1u W=5u M=2 NRD=1 NRS=2 DTEMP=15\n{}\n.option temp=35 tnom=27 reltol=1e-5",
        model("NMOS", 1., 10)
    ))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut reused = config.prepared_circuit(&netlist, declarations(&bundle))?;
    for temperature in [35., 60., 35.] {
        let current = config
            .clone()
            .at_temperature(temperature, &netlist.location)?;
        let mut fresh = current.prepared_circuit(&netlist, declarations(&bundle))?;
        let a = solve(
            &mut reused,
            &current,
            AnalysisKind::Transient,
            &["1n", "150n", "0", "1n"],
        )?;
        let b = solve(
            &mut fresh,
            &current,
            AnalysisKind::Transient,
            &["1n", "150n", "0", "1n"],
        )?;
        for t in [5e-9, 20e-9, 50e-9, 95e-9, 140e-9] {
            let mut kcl = 0.;
            for name in ["i(vd)", "i(vg)", "i(vs)", "i(vb)"] {
                let x = at(&a, name, t);
                close(x, at(&b, name, t), 2e-6, 1e-12, name);
                kcl += x;
            }
            close(kcl, 0., 0., 1e-11, "transient terminal KCL");
        }
        assert!(
            at(&a, "i(vg)", 20e-9).abs() > 1e-9,
            "gate displacement current"
        );
    }
    Ok(())
}

fn at(plot: &Plot, name: &str, t: f64) -> f64 {
    let time = plot.column("time").unwrap();
    let values = plot.column(name).unwrap();
    let hi = time.partition_point(|v| v.re < t).min(time.len() - 1);
    let lo = hi.saturating_sub(1);
    if lo == hi {
        return values[lo].re;
    }
    let f = (t - time[lo].re) / (time[hi].re - time[lo].re);
    (values[hi].re - values[lo].re).mul_add(f, values[lo].re)
}

#[test]
fn source_berkeley_transient_matches_independent_ngspice47() -> anyhow::Result<()> {
    let witness = include_str!("fixtures/prepared_bsim3/berkeley-transient-ngspice47.tsv");
    for (family, sign) in [("NMOS", 1.), ("PMOS", -1.)] {
        let core = format!(
            "vd d 0 {}\nvg g 0 pwl(0 {} 10n {} 40n {} 80n {} 110n {} 150n {})\nvs s 0 0\nvb b 0 {}\nM1 d g s b nn L=1u W=5u M=2 AD=2p AS=3p PD=7u PS=9u NRD=0 NRS=0",
            0.8 * sign,
            0.8 * sign,
            0.8 * sign,
            1.4 * sign,
            1.4 * sign,
            0.8 * sign,
            0.8 * sign,
            -0.2 * sign
        );
        let model = model(family, sign, 10);
        let (bundle, netlist) = produce(&format!(
            "{core} DTEMP=15\n{model}\n.option temp=35 tnom=27 reltol=1e-6"
        ))?;
        let config = RunConfig::from_netlist(&netlist)?;
        let mut circuit = config.prepared_circuit(&netlist, declarations(&bundle))?;
        let ours = solve(
            &mut circuit,
            &config,
            AnalysisKind::Transient,
            &["0.1n", "150n", "0", "0.1n"],
        )?;
        let mut count = 0;
        for row in witness.lines().skip(1) {
            let mut fields = row.split('\t');
            if fields.next() != Some(family) {
                continue;
            }
            let t: f64 = fields.next().expect("sample time").parse()?;
            for name in ["i(vd)", "i(vg)", "i(vs)", "i(vb)"] {
                let expected: f64 = fields.next().expect("terminal current").parse()?;
                close(at(&ours, name, t), expected, 1e-3, 1e-12, name);
            }
            assert!(fields.next().is_none());
            count += 1;
        }
        assert_eq!(count, 8);
    }
    Ok(())
}

#[test]
fn specialized_hierarchy_retains_distinct_source_occurrences() -> anyhow::Result<()> {
    let (bundle, netlist) = produce(
        ".option parhier=local defad=9p defnrd=2\n.subckt cell d g s params: width=3u vt=.5\n.model local nmos level=53 version=3.3 acm=10 vth0={vt} rsh=100\nM1 d g s s local L=1u W={width} NRD=1 NRS=2 DTEMP=15\n.ends cell\nX1 a g 0 cell width=3u vt=.5 m=2\nX2 b g 0 cell width=6u vt=.8 m=3\nVa a 0 1\nVb b 0 1\nVg g 0 1.4",
    )?;
    assert_eq!(bundle.bsim3.occurrences.len(), 2);
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.prepared_circuit(&netlist, declarations(&bundle))?;
    let op = solve(&mut circuit, &config, AnalysisKind::OperatingPoint, &[])?;
    let a = op.value("i(va)", 0).unwrap().re;
    let b = op.value("i(vb)", 0).unwrap().re;
    assert!(a < 0. && b < 0. && (a - b).abs() > 1e-8);
    Ok(())
}

#[test]
fn source_berkeley_dc_ac_match_independent_ngspice47() -> anyhow::Result<()> {
    let witness = include_str!("fixtures/prepared_bsim3/berkeley-static-ngspice47.tsv");
    let charge_witness = include_str!("fixtures/prepared_bsim3/berkeley-charge-ngspice47.tsv");
    for (family, sign) in [("NMOS", 1.), ("PMOS", -1.)] {
        for reverse in [false, true] {
            let (vd, vg, vs, vb) = if reverse {
                (-0.2 * sign, 1.4 * sign, 0.3 * sign, -0.5 * sign)
            } else {
                (0.8 * sign, 1.4 * sign, 0.1 * sign, -0.2 * sign)
            };
            let (bundle, netlist) = produce(&format!(
                "vd d 0 dc {vd} ac 1\nvg g 0 dc {vg} ac 0.3\nvs s 0 dc {vs} ac 0.2\nvb b 0 dc {vb} ac -0.1\nM1 d g s b nn L=1u W=5u M=2 AD=2p AS=3p PD=7u PS=9u NRD=0 NRS=0 DTEMP=15\n{} CGBO=0\n.option temp=35 tnom=27 reltol=1e-8",
                model(family, sign, 10)
            ))?;
            let reversed = if reverse { "1" } else { "0" };
            let charge_row = charge_witness
                .lines()
                .skip(1)
                .find_map(|row| {
                    let mut fields = row.split('\t');
                    (fields.next() == Some(family) && fields.next() == Some(reversed))
                        .then_some(fields)
                })
                .expect("charge reference for each polarity and orientation");
            let slopes = charge_row
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(slopes.len(), 4);
            let config = RunConfig::from_netlist(&netlist)?;
            let mut circuit = config.prepared_circuit(&netlist, declarations(&bundle))?;
            let dc = solve(
                &mut circuit,
                &config,
                AnalysisKind::DcSweep,
                &[
                    "vg",
                    &(0.5 * sign).to_string(),
                    &(1.5 * sign).to_string(),
                    &(0.25 * sign).to_string(),
                ],
            )?;
            let ac = solve(
                &mut circuit,
                &config,
                AnalysisKind::Ac,
                &["lin", "3", "1meg", "3meg"],
            )?;
            for (tag, plot) in [("dc", &dc), ("ac", &ac)] {
                let mut index = 0;
                for row in witness.lines().skip(1) {
                    let mut fields = row.split('\t');
                    if fields.next() != Some(family)
                        || fields.next() != Some(reversed)
                        || fields.next() != Some(tag)
                    {
                        continue;
                    }
                    let x: f64 = fields.next().expect("coordinate").parse()?;
                    close(
                        plot.value(if tag == "dc" { "v(g)" } else { "frequency" }, index)
                            .unwrap()
                            .re,
                        x,
                        1e-12,
                        1e-15,
                        "reference coordinate",
                    );
                    for (name, slope) in ["i(vd)", "i(vg)", "i(vs)", "i(vb)"]
                        .into_iter()
                        .zip(&slopes)
                    {
                        let re: f64 = fields.next().expect("real current").parse()?;
                        let native_im: f64 = fields.next().expect("imaginary current").parse()?;
                        // CTM's native b3ld.c omits a product-rule term in
                        // dVdseffCV/dVb. Use central differences of ngspice's
                        // conserved terminal charges, not the flawed analytic
                        // susceptance. The original C AC values remain recorded.
                        let im = if tag == "ac" {
                            -std::f64::consts::TAU * x * slope
                        } else {
                            native_im
                        };
                        let actual = plot.value(name, index).unwrap();
                        close(actual.re, re, 1e-6, 1e-12, name);
                        close(actual.im, im, 1e-6, 1e-12, name);
                    }
                    assert!(fields.next().is_none());
                    index += 1;
                }
                assert_eq!(index, if tag == "dc" { 5 } else { 3 });
                assert_eq!(index, plot.point_count());
            }
        }
    }
    Ok(())
}

#[path = "support/bsim_physical.rs"]
mod bsim_physical;

#[test]
fn prepared_source_occurrence_retains_physical_taylor_histories() -> anyhow::Result<()> {
    for (family, polarity) in [("NMOS", 1.), ("PMOS", -1.)] {
        // Exercise the common CAPMOD=3 germ with distributed series nodes.
        // The release-specific circuit suite covers all four CAPMOD selectors.
        for (nrd, nrs, bulk) in [(0, 0, "b"), (2, 3, "b"), (2, 3, "s")] {
            let body = format!(
                "M1 d g s {bulk} nn L=1u W=5u M=2 AD=2p AS=3p PD=7u PS=9u NRD={nrd} NRS={nrs} DTEMP=15\n{} CAPMOD=3\n.option temp=50 tnom=27",
                model(family, polarity, 10)
            );
            let (bundle, netlist) = produce(&body)?;
            let config = RunConfig::from_netlist(&netlist)?;
            let mut circuit = config.prepared_circuit(&netlist, declarations(&bundle))?;
            circuit.finalize()?;
            bsim_physical::verify_germ(&circuit, &config.context().model_context(), polarity)?;
        }
    }
    Ok(())
}

#[path = "prepared_bsim3/releases.rs"]
mod releases;

#[test]
fn prepared_mos_tables_preserve_family_and_occurrence_identity() -> anyhow::Result<()> {
    let (bundle, netlist) = produce(
        "vd d 0 1\nvg g 0 1\n.param width=3u\n.model n nmos level=54 version=4.5 acm=10\nm1 d g 0 0 n l=1u w={width}",
    )?;
    assert_eq!(bundle.bsim4.occurrences.len(), 1);
    let config = RunConfig::from_netlist(&netlist)?;
    let missing = PreparedDeclarations {
        bsim4: None,
        ..declarations(&bundle)
    };
    assert!(matches!(
        config.prepared_circuit(&netlist, missing),
        Err(error) if error.to_string().contains("prepared_bsim4_v1 model requires its occurrence declarations")
    ));
    let mut wrong = bundle.bsim4.clone();
    wrong.occurrences.values_mut().next().unwrap().instance_name = "other".into();
    let invalid = PreparedDeclarations {
        bsim4: Some(&wrong),
        ..declarations(&bundle)
    };
    assert!(matches!(
        config.prepared_circuit(&netlist, invalid),
        Err(error) if error.to_string().contains("prepared MOS source occurrence identity mismatch")
    ));
    assert!(matches!(
        CircuitParameterPlan::with_declarations(netlist.clone(), &["width"], invalid),
        Err(error) if error.to_string().contains("prepared MOS source occurrence identity mismatch")
    ));
    let swapped = PreparedDeclarations {
        bsim3: Some(&bundle.bsim4),
        bsim4: None,
        ..declarations(&bundle)
    };
    assert!(config.prepared_circuit(&netlist, swapped).is_err());
    let mut edited = netlist.clone();
    let instance = edited.devices.iter_mut().find(|i| i.name == "m1").unwrap();
    instance
        .parameters
        .push(ngspice_rs::netlist::ast::ParameterAssignment {
            name: "w".into(),
            value: "9u".into(),
            kind: ngspice_rs::netlist::ast::ParameterKind::Scalar,
            location: instance.location.clone(),
        });
    assert!(matches!(
        config.prepared_circuit(&edited, declarations(&bundle)),
        Err(error) if error.to_string().contains("marker must identify exactly one unmodified four-terminal occurrence")
    ));
    Ok(())
}

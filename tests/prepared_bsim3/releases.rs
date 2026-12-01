//! Exact source-release binding and independent loaded circuit witnesses.
use super::{close, declarations, produce, solve};
use anyhow::{Context, Result, ensure};
use ngspice_rs::analysis::{
    AnalysisInput, Plot, RunConfig, optimization::parameters::CircuitParameterPlan,
};
use ngspice_rs::netlist::eval::EvalBudget;
use ngspice_rs::primitives::AnalysisKind;

struct Case<'a> {
    version: &'a str,
    sign: f64,
    capmod: i32,
    nqs: i32,
}

impl<'a> Case<'a> {
    fn parse(fields: &mut std::str::SplitWhitespace<'a>) -> Result<Self> {
        Ok(Self {
            version: fields.next().context("release")?,
            sign: fields.next().context("polarity")?.parse()?,
            capmod: fields.next().context("CAPMOD")?.parse()?,
            nqs: fields.next().context("NQSMOD")?.parse()?,
        })
    }

    fn deck(&self, level: u32, transient: bool, uic: bool) -> String {
        let Self {
            version,
            sign,
            capmod,
            nqs,
        } = self;
        let family = if *sign > 0. { "nmos" } else { "pmos" };
        let gate = if transient {
            format!("sin({} {} 500meg)", 1.2 * sign, 0.15 * sign)
        } else {
            format!("dc {} ac 1", 1.2 * sign)
        };
        let initial = if uic {
            format!(" ic=({},{},{})", 0.8 * sign, 1.2 * sign, -0.2 * sign)
        } else {
            String::new()
        };
        let hint = if uic {
            format!(
                "\n.ic v(d)={} v(g)={} v(b)={} v(s)=0",
                0.8 * sign,
                1.2 * sign,
                -0.2 * sign
            )
        } else {
            String::new()
        };
        format!(
            "vd supply 0 {}\nvg g 0 {gate}\nvb b 0 {}\nvs s 0 0\nrl supply d 2k\ncl d 0 500f\nm1 d g s b mm l=1u w=5u m=2 ad=2p as=3p pd=7u ps=9u nrd=0 nrs=0{initial}\n.model mm {family} level={level} version={version} acm=10 capmod={capmod} xpart=0 nqsmod={nqs} vth0={} k1=0.5 k2=-0.02 tox=8n rsh=25 cgso=3e-10 cgdo=2e-10 cgbo=0 cj=5e-4 cjsw=1e-10 cjswg=2e-10 js=1e-4 alpha0=1e-8 beta0=0.1\n.options temp=27 tnom=27 reltol=1e-7 abstol=1e-14 vntol=1e-10 gmin=1e-12{hint}",
            1.8 * sign,
            -0.2 * sign,
            0.6 * sign
        )
    }
}

const OUTPUTS: [&str; 5] = ["v(d)", "i(vd)", "i(vg)", "i(vs)", "i(vb)"];

fn sample(plot: &Plot, name: &str, time: f64) -> Result<f64> {
    let times = plot.column("time").context("time column")?;
    let values = plot.column(name).context("output column")?;
    let hi = times.partition_point(|value| value.re < time);
    if let Some(value) = times.get(hi)
        && value.re.to_bits() == time.to_bits()
    {
        return Ok(values[hi].re);
    }
    ensure!(
        hi > 0 && hi < times.len(),
        "{time:e} outside accepted time grid"
    );
    let lo = hi - 1;
    let f = (time - times[lo].re) / (times[hi].re - times[lo].re);
    Ok((values[hi].re - values[lo].re).mul_add(f, values[lo].re))
}

fn compare_sweep(plot: &Plot, rows: &[&str], ac: bool) -> Result<()> {
    assert_eq!(plot.point_count(), rows.len());
    for (index, row) in rows.iter().enumerate() {
        let data = row
            .split_whitespace()
            .skip(5)
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        assert_eq!(data.len(), if ac { 11 } else { 6 });
        close(
            plot.value(if ac { "frequency" } else { "v(g)" }, index)
                .context("sweep coordinate")?
                .re,
            data[0],
            1e-12,
            1e-15,
            row,
        );
        for (i, name) in OUTPUTS.into_iter().enumerate() {
            let actual = plot.value(name, index).context("sweep output")?;
            if ac {
                close(actual.re, data[1 + 2 * i], 1e-5, 1e-12, row);
                close(actual.im, data[2 + 2 * i], 1e-5, 1e-12, row);
            } else {
                close(actual.re, data[1 + i], 2e-6, 1e-12, row);
            }
        }
    }
    Ok(())
}

#[test]
fn exact_release_loaded_dc_and_ac_match_ngspice() -> Result<()> {
    let rows = include_str!("../fixtures/prepared_bsim3/releases-ngspice47.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 512);
    for group in rows.as_chunks::<16>().0 {
        let case = Case::parse(&mut group[0].split_whitespace())?;
        let (bundle, netlist) = produce(&case.deck(53, false, false))?;
        let config = RunConfig::from_netlist(&netlist)?;
        let mut circuit = config.prepared_circuit(&netlist, declarations(&bundle))?;
        assert_eq!(
            circuit
                .device("m1")
                .context("MOS occurrence")?
                .state_count(),
            if case.nqs == 1 { 31 } else { 28 }
        );
        let dc = solve(
            &mut circuit,
            &config,
            AnalysisKind::DcSweep,
            &[
                "vg",
                &(0.6 * case.sign).to_string(),
                &(1.6 * case.sign).to_string(),
                &(0.25 * case.sign).to_string(),
            ],
        )?;
        compare_sweep(&dc, &group[..5], false)?;
        let ac = solve(
            &mut circuit,
            &config,
            AnalysisKind::Ac,
            &["dec", "1", "1meg", "100meg"],
        )?;
        compare_sweep(&ac, &group[5..8], true)?;
    }
    Ok(())
}

fn compare_transient(case: &Case<'_>, reference: &[&str], uic: bool) -> Result<()> {
    let (bundle, netlist) = produce(&case.deck(53, true, uic))?;
    let config = RunConfig::from_netlist(&netlist)?;
    let mut circuit = config.prepared_circuit(&netlist, declarations(&bundle))?;
    assert_eq!(
        circuit
            .device("m1")
            .context("MOS occurrence")?
            .has_start_settings(),
        uic
    );
    let step = if uic { "0.125p" } else { "0.5p" };
    let mut request =
        AnalysisInput::with_arguments(AnalysisKind::Transient, [step, "1.1n", "0", step]);
    request.uic = uic;
    let plan = config.plan(request)?;
    assert_eq!(plan.initial_conditions().len(), if uic { 4 } else { 0 });
    let plot = plan.run(&mut circuit, &config.context())?;
    for row in reference {
        let data = row
            .split_whitespace()
            .skip(5)
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        assert_eq!(data.len(), 6);
        for (i, name) in OUTPUTS.into_iter().enumerate() {
            close(
                sample(&plot, name, data[0])?,
                data[i + 1],
                2e-5,
                if i == 0 { 1e-8 } else { 1e-12 },
                row,
            );
        }
    }
    Ok(())
}

#[test]
fn exact_release_loaded_transients_match_ngspice() -> Result<()> {
    let rows = include_str!("../fixtures/prepared_bsim3/releases-ngspice47.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 512);
    for group in rows.as_chunks::<16>().0 {
        let case = Case::parse(&mut group[0].split_whitespace())?;
        compare_transient(&case, &group[8..12], false)?;
    }
    Ok(())
}

#[test]
fn exact_release_consistent_uic_matches_independent_charge_start() -> Result<()> {
    let rows = include_str!("../fixtures/prepared_bsim3/consistent-uic-ngspice47.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 160);
    for group in rows.as_chunks::<5>().0 {
        let case = Case::parse(&mut group[0].split_whitespace())?;
        compare_transient(&case, group, true)?;
    }
    Ok(())
}

#[test]
#[expect(
    clippy::literal_string_with_formatting_args,
    reason = "the fixture contains literal SPICE parameter expressions, not Rust format placeholders"
)]
fn selected_release_start_settings_and_candidate_switch_are_transactional() -> Result<()> {
    let (bundle, netlist) = produce(
        ".param width=3u\n.model n.1 nmos level=49 version=3.24 lmin=1u lmax=2u wmin=1u wmax=5u vth0=.5 wmlt=2 lmlt=.8 nqsmod=1\n.model n.2 nmos level=53 version=3.3 lmin=1u lmax=2u wmin=5u wmax=10u vth0=.8 wmlt=.5 lmlt=1.2 capmod=1\nM1 d g s s n L=1u W={width} IC=(0.2,0.9,-0.1) NRD=0 NRS=0\nVd d 0 1\nVg g 0 1.4\nVs s 0 0",
    )?;
    let plan = CircuitParameterPlan::with_declarations(netlist, &["width"], declarations(&bundle))?;
    let mut session = plan.session()?;
    let mut baseline = None;
    for (width, states) in [(3e-6, 31), (5e-6, 28), (9e-6, 28), (3e-6, 31)] {
        session.update(&[width], &mut EvalBudget::default())?;
        let context = session.analysis_context();
        let circuit = session.circuit_mut();
        let device = circuit.device("m1").context("MOS occurrence")?;
        assert_eq!(device.state_count(), states);
        assert!(device.has_start_settings());
        let op = AnalysisInput::new(AnalysisKind::OperatingPoint)
            .resolve()?
            .run(circuit, &context)?;
        let current = op.value("i(vd)", 0).context("drain current")?.re;
        if states == 31 {
            close(
                current,
                *baseline.get_or_insert(current),
                1e-12,
                1e-18,
                "mixed release A/B/A",
            );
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
            .context("MOS occurrence")?
            .state_count(),
        31
    );
    Ok(())
}

#[test]
fn off_and_partial_ic_are_not_lost_by_source_binding() -> Result<()> {
    for version in ["3.24", "3.3"] {
        for (extra, expected) in [
            ("", false),
            ("OFF", true),
            ("IC=(0)", true),
            ("IC=(0.1,0.2)", true),
            ("IC=(0.1,0.2,-0.3)", true),
        ] {
            let (bundle, netlist) = produce(&format!(
                "vd d 0 .8\nvg g 0 1.2\nm1 d g 0 0 mm l=1u w=5u {extra}\n.model mm nmos level=49 version={version}"
            ))?;
            let config = RunConfig::from_netlist(&netlist)?;
            let circuit = config.prepared_circuit(&netlist, declarations(&bundle))?;
            assert_eq!(
                circuit
                    .device("m1")
                    .context("MOS occurrence")?
                    .has_start_settings(),
                expected,
                "{version}: {extra}"
            );
        }
    }
    Ok(())
}

fn equal_plots(left: &Plot, right: &Plot, outputs: &[&str], label: &str) -> Result<()> {
    assert_eq!(left.point_count(), right.point_count(), "{label}");
    for row in 0..left.point_count() {
        for name in outputs {
            let a = left
                .value(name, row)
                .with_context(|| format!("{label}: missing {name}"))?;
            let b = right
                .value(name, row)
                .with_context(|| format!("{label}: missing {name}"))?;
            close(a.re, b.re, 1e-10, 1e-15, label);
            close(a.im, b.im, 1e-10, 1e-15, label);
        }
    }
    Ok(())
}

#[test]
fn hspice_level_defaults_equal_explicit_charge_selectors() -> Result<()> {
    for version in ["3.24", "3.3"] {
        for (level, capmod, xpart) in [(49, 0, 1), (53, 3, 0)] {
            let case = Case {
                version,
                sign: 1.,
                capmod,
                nqs: 0,
            };
            let explicit = case
                .deck(level, false, false)
                .replace("xpart=0", &format!("xpart={xpart}"));
            let implicit = explicit.replace(&format!(" capmod={capmod} xpart={xpart}"), "");
            let (eb, en) = produce(&explicit)?;
            let (ib, inn) = produce(&implicit)?;
            let ec = RunConfig::from_netlist(&en)?;
            let ic = RunConfig::from_netlist(&inn)?;
            let mut e = ec.prepared_circuit(&en, declarations(&eb))?;
            let mut i = ic.prepared_circuit(&inn, declarations(&ib))?;
            for (kind, args) in [
                (AnalysisKind::OperatingPoint, vec![]),
                (AnalysisKind::Ac, vec!["dec", "1", "1meg", "100meg"]),
            ] {
                let left = solve(&mut e, &ec, kind, &args)?;
                let right = solve(&mut i, &ic, kind, &args)?;
                equal_plots(&left, &right, &OUTPUTS, version)?;
            }
        }
    }
    Ok(())
}

#[test]
fn source_lithography_is_applied_once_across_tasks_and_ambient_changes() -> Result<()> {
    for version in ["3.24", "3.3"] {
        let case = Case {
            version,
            sign: 1.,
            capmod: 3,
            nqs: 1,
        };
        let explicit = case.deck(53, false, false);
        let source = explicit
            .replace("l=1u w=5u", "l=1.25u w=2.5u")
            .replace(" acm=10", " acm=10 lmlt=.8 wmlt=2");
        let (sb, sn) = produce(&source)?;
        let (eb, en) = produce(&explicit)?;
        let sc = RunConfig::from_netlist(&sn)?;
        let ec = RunConfig::from_netlist(&en)?;
        let mut s = sc.prepared_circuit(&sn, declarations(&sb))?;
        let mut e = ec.prepared_circuit(&en, declarations(&eb))?;
        for temperature in [27., 27., 65., 65., 27.] {
            let s_config = sc.clone().at_temperature(temperature, &sn.location)?;
            let e_config = ec.clone().at_temperature(temperature, &en.location)?;
            for (kind, args) in [
                (AnalysisKind::OperatingPoint, vec![]),
                (AnalysisKind::Ac, vec!["dec", "1", "1meg", "100meg"]),
            ] {
                let left = solve(&mut s, &s_config, kind, &args)?;
                let right = solve(&mut e, &e_config, kind, &args)?;
                equal_plots(&left, &right, &OUTPUTS, version)?;
            }
        }
    }
    Ok(())
}

#[test]
fn source_v33_acnqs_has_independent_frequency_dependent_response() -> Result<()> {
    let rows = include_str!("../fixtures/prepared_bsim3/acnqs-ngspice47.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 48);
    for group in rows.as_chunks::<3>().0 {
        let case = Case::parse(&mut group[0].split_whitespace())?;
        let body = case
            .deck(53, false, false)
            .replace(" nqsmod=", " acnqsmod=1 nqsmod=");
        let (bundle, netlist) = produce(&body)?;
        let config = RunConfig::from_netlist(&netlist)?;
        let mut circuit = config.prepared_circuit(&netlist, declarations(&bundle))?;
        assert_eq!(
            circuit
                .device("m1")
                .context("MOS occurrence")?
                .state_count(),
            if case.nqs == 1 { 31 } else { 28 }
        );
        let ac = solve(
            &mut circuit,
            &config,
            AnalysisKind::Ac,
            &["dec", "1", "1meg", "100meg"],
        )?;
        compare_sweep(&ac, group, true)?;
    }
    Ok(())
}

#[test]
fn exact_source_noise_boundary_does_not_substitute_native_laws() -> Result<()> {
    for version in ["3.24", "3.3"] {
        for nqs in [0, 1] {
            let case = Case {
                version,
                sign: 1.,
                capmod: 3,
                nqs,
            };
            let (bundle, netlist) = produce(&case.deck(53, false, false))?;
            let config = RunConfig::from_netlist(&netlist)?;
            let mut circuit = config.prepared_circuit(&netlist, declarations(&bundle))?;
            let result = solve(
                &mut circuit,
                &config,
                AnalysisKind::Noise,
                &["v(d)", "vg", "lin", "1", "1k", "1k"],
            );
            let Err(error) = result else {
                anyhow::bail!("unqualified source noise admitted: {version}, {nqs}")
            };
            ensure!(
                error
                    .to_string()
                    .contains("prepared BSIM3 source noise is not qualified"),
                "{error:#}"
            );
        }
    }
    let old = Case {
        version: "3.24",
        sign: 1.,
        capmod: 3,
        nqs: 0,
    };
    let error = match produce(
        &old.deck(53, false, false)
            .replace(" nqsmod=", " acnqsmod=1 nqsmod="),
    ) {
        Err(error) => error,
        Ok((bundle, netlist)) => {
            let config = RunConfig::from_netlist(&netlist)?;
            match config.prepared_circuit(&netlist, declarations(&bundle)) {
                Err(error) => error.into(),
                Ok(_) => anyhow::bail!("v3.2.4 admitted ACNQSMOD"),
            }
        }
    };
    ensure!(error.to_string().contains("acnqsmod"), "{error:#}");
    Ok(())
}

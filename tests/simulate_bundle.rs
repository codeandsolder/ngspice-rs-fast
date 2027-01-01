//! Exercise the published producer bundle through the production native CLI.

use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};

use ngspice_rs::{
    analysis::{RawFile, RawFormat},
    cli::simulate::{Report, run_bundle},
    primitives::AnalysisKind,
};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, ModelTarget, Options, PreparedBundle, Request, SourceInput,
    WorkBudget,
    bundle::{validate, write_manifest},
    prepare,
};
use serde_json::{Value, json};

fn publish(bundle: &PreparedBundle, directory: &Path) -> anyhow::Result<()> {
    validate(bundle)?;
    fs::create_dir(directory)?;
    for artifact in bundle.artifacts() {
        fs::write(directory.join(&artifact.filename), &artifact.bytes)?;
    }
    write_manifest(bundle, fs::File::create(directory.join("manifest.json"))?)
}

fn produced(
    format: InputFormat,
    deck: &str,
) -> anyhow::Result<(tempfile::TempDir, PreparedBundle, PathBuf)> {
    produced_with_options(format, deck, &Options::default())
}

fn produced_with_options(
    format: InputFormat,
    deck: &str,
    options: &Options,
) -> anyhow::Result<(tempfile::TempDir, PreparedBundle, PathBuf)> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("source.sp");
    fs::write(&source, deck)?;
    let bundle = prepare(
        &Request {
            format,
            input: SourceInput::File(source.clone()),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        options,
        &Cancellation::default(),
    )?;
    let output = dir.path().join("prepared");
    publish(&bundle, &output)?;
    fs::remove_file(source)?;
    Ok((dir, bundle, output))
}

fn run(directory: &Path) -> anyhow::Result<(Report, RawFile)> {
    let output = directory.with_extension("raw");
    let report = run_bundle(directory, &output, true, Some(RawFormat::Ascii), None)?;
    let raw = RawFile::load(&output)?;
    Ok((report, raw))
}

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual:e} != {expected:e}"
    );
}

#[test]
fn three_dialects_use_the_complete_bundle_and_analytic_divider() -> anyhow::Result<()> {
    for format in [
        InputFormat::NativeDeck,
        InputFormat::LtspiceDeck,
        InputFormat::HspiceDeck,
    ] {
        let (_dir, bundle, directory) = produced(
            format,
            "Divider\nV1 in 0 2\nR1 in out 1k\nR2 out 0 1k\n.op\n.end\n",
        )?;
        assert!(!bundle.origin.exists());
        let output = directory.with_extension("raw");
        let binary = std::env::var_os("CARGO_BIN_EXE_spice-rs")
            .ok_or_else(|| anyhow::anyhow!("missing Cargo CLI executable"))?;
        let command = Command::new(binary)
            .arg("simulate-bundle")
            .arg("--format")
            .arg("ascii")
            .arg("--output")
            .arg(&output)
            .arg(&directory)
            .output()?;
        anyhow::ensure!(
            command.status.success(),
            "{}",
            String::from_utf8_lossy(&command.stderr)
        );
        let raw = RawFile::load(output)?;
        assert_eq!(raw.plots.len(), 1);
        close(raw.plots[0].plot.value("v(out)", 0).unwrap().re, 1., 1e-10);
        close(
            raw.plots[0].plot.value("i(v1)", 0).unwrap().re,
            -0.001,
            1e-12,
        );
    }
    Ok(())
}

#[test]
fn native_bundle_preserves_native_batch_selection_and_measurements() -> anyhow::Result<()> {
    let (_dir, _, directory) = produced(
        InputFormat::NativeDeck,
        "Output divider\nV1 in 0 2\nR1 in out 1k\nR2 out 0 1k\n.tran .1m 1m\n.op\n.save v(out)\n.measure tran peak MAX v(in)\n.end\n",
    )?;
    let (report, raw) = run(&directory)?;
    assert_eq!(
        report
            .plots
            .iter()
            .map(|plot| plot.analysis)
            .collect::<Vec<_>>(),
        [AnalysisKind::OperatingPoint, AnalysisKind::Transient]
    );
    assert_eq!(raw.plots.len(), 2);
    assert!(raw.plots[1].plot.variable_index("v(in)").is_none());
    close(report.plots[1].measurements[0].value, 2., 1e-10);
    Ok(())
}

#[test]
fn independent_ltspice_candidates_follow_source_plan_order() -> anyhow::Result<()> {
    let (_dir, _, directory) = produced(
        InputFormat::LtspiceDeck,
        "Stepped divider\n.param r=1k\nV1 in 0 2\nR1 in out {r}\nR2 out 0 1k\n.step param r list 1k 2k 3k\n.tran 0 .002 0 .0001\n.op\n.end\n",
    )?;
    let (report, raw) = run(&directory)?;
    assert_eq!(raw.plots.len(), 6);
    for (index, plot) in raw.plots.iter().enumerate() {
        assert_eq!(
            report.plots[index].analysis,
            if index < 3 {
                AnalysisKind::Transient
            } else {
                AnalysisKind::OperatingPoint
            }
        );
        let expected = [1., 2. / 3., 0.5][index % 3];
        close(plot.plot.value("v(out)", 0).unwrap().re, expected, 1e-10);
    }
    Ok(())
}

#[test]
fn repeat_waveform_and_hspice_initial_state_use_typed_declarations() -> anyhow::Result<()> {
    let (_dir, bundle, directory) = produced(
        InputFormat::LtspiceDeck,
        "Repeated waveform\nV1 in 0 PWL REPEAT FOR 2 (0 0 .001 2 .002 0) ENDREPEAT\nR1 in 0 1k\n.tran 0 .004 0 .0001\n.end\n",
    )?;
    assert_eq!(bundle.waveforms.len(), 1);
    let (_, raw) = run(&directory)?;
    let plot = &raw.plots[0].plot;
    let times = plot.column("time").unwrap();
    let voltages = plot.column("v(in)").unwrap();
    assert!(
        times
            .iter()
            .zip(voltages)
            .any(|(t, v)| (t.re - 0.003).abs() < 1e-12 && (v.re - 2.).abs() < 1e-10)
    );
    let (_dir, bundle, directory) = produced(
        InputFormat::HspiceDeck,
        "* initialized RC\nV1 in 0 0\nR1 in out 1k\nC1 out 0 1u IC=2\n.option DELMAX=1u\n.tran 1u .0005 UIC\n.end\n",
    )?;
    // The rawfile must contain the decay of the initialized capacitor,
    // not the zero trajectory of a source deck with omitted initialization.
    assert!(bundle.analysis_plan.is_some());
    let (_, raw) = run(&directory)?;
    let plot = &raw.plots[0].plot;
    let times = plot.column("time").unwrap();
    let voltages = plot.column("v(out)").unwrap();
    let last = times.len() - 1;
    close(
        voltages[last].re,
        2. * (-times[last].re / 0.001).exp(),
        2e-3,
    );
    Ok(())
}

#[test]
fn simplis_transient_save_window_preserves_hard_and_omitted_initial_state() -> anyhow::Result<()> {
    for (save, expected_start) in [("0", 0.0), ("1.37u", 1.37e-6)] {
        let deck = format!(
            "* Authored SIMPLIS RC and RL\nV1 in 0 1\nR1 in rc 1k\nC1 rc 0 1n IC=0\nR2 in free 1k\nC2 free 0 1n\nR3 in rl 1k\nL1 rl 0 1m IC=0\nR4 in short 1k\nL2 short 0 1m\n.TRAN 5u {save}\n.END\n"
        );
        let (_dir, bundle, directory) = produced(InputFormat::SimplisDeck, &deck)?;
        assert_eq!(
            bundle.initial_conditions.as_ref().unwrap().mode.as_deref(),
            Some("1")
        );
        assert!(!bundle.origin.exists());
        let (report, raw) = run(&directory)?;
        assert_eq!(report.plots[0].analysis, AnalysisKind::Transient);
        assert_eq!(raw.plots.len(), 1);
        let plot = &raw.plots[0].plot;
        let times = plot.column("time").unwrap();
        assert!(times.len() > 2);
        close(times[0].re, expected_start, 1e-19);
        close(times.last().unwrap().re, 5e-6, 1e-19);
        assert!(
            times
                .iter()
                .zip(times.iter().skip(1))
                .all(|(a, b)| a.re < b.re)
        );
        for (index, time) in times.iter().enumerate() {
            let rising = -(-time.re / 1e-6).exp_m1();
            close(plot.value("v(rc)", index).unwrap().re, rising, 3e-4);
            close(plot.value("i(l1)", index).unwrap().re, rising * 1e-3, 3e-7);
            close(plot.value("v(free)", index).unwrap().re, 1., 1e-9);
            close(plot.value("i(l2)", index).unwrap().re, 1e-3, 1e-12);
        }
    }
    Ok(())
}

#[test]
fn simplis_transient_parameterized_times_and_init_override_execute_cli() -> anyhow::Result<()> {
    let (_dir, _, directory) = produced(
        InputFormat::SimplisDeck,
        "* Authored initial-condition override\n.VAR stop=5u\n.VAR save=1u\nV1 in 0 1\nR1 in rc 1k\nC1 rc 0 1n IC=0\n.INIT V(C1)=0.25\n.TRAN {stop} {save}\n.END\n",
    )?;
    let output = directory.with_extension("raw");
    let binary = std::env::var_os("CARGO_BIN_EXE_spice-rs")
        .ok_or_else(|| anyhow::anyhow!("missing Cargo CLI executable"))?;
    let command = Command::new(binary)
        .arg("simulate-bundle")
        .arg("--format")
        .arg("ascii")
        .arg("--output")
        .arg(&output)
        .arg(&directory)
        .output()?;
    anyhow::ensure!(
        command.status.success(),
        "{}",
        String::from_utf8_lossy(&command.stderr)
    );
    let raw = RawFile::load(&output)?;
    let plot = &raw.plots[0].plot;
    let times = plot.column("time").unwrap();
    close(times[0].re, 1e-6, 1e-19);
    close(times.last().unwrap().re, 5e-6, 1e-19);
    for (index, time) in times.iter().enumerate() {
        let expected = 0.75_f64.mul_add(-(-time.re / 1e-6).exp(), 1.);
        close(plot.value("v(rc)", index).unwrap().re, expected, 3e-4);
    }
    Ok(())
}

#[test]
fn simplis_transient_requires_initialization_sidecar() -> anyhow::Result<()> {
    let (_dir, _, directory) = produced(
        InputFormat::SimplisDeck,
        "* Explicit IC\nV1 in 0 1\nR1 in rc 1k\nC1 rc 0 1n IC=0\n.TRAN 5u 0\n.END\n",
    )?;
    let manifest = directory.join("manifest.json");
    let mut value: Value = serde_json::from_slice(&fs::read(&manifest)?)?;
    value["initial_conditions"] = Value::Null;
    fs::write(manifest, serde_json::to_vec(&value)?)?;
    let output = directory.with_extension("raw");
    fs::write(&output, "existing output")?;
    let error = run_bundle(&directory, &output, true, Some(RawFormat::Ascii), None).unwrap_err();
    assert!(
        error.to_string().contains("initialization sidecar"),
        "{error}"
    );
    assert_eq!(fs::read(output)?, b"existing output");
    Ok(())
}

#[test]
fn simplis_transient_invalid_save_window_cannot_replace_output() -> anyhow::Result<()> {
    for arguments in ["0 0", "1u -1n", "1u 1u", "1u 2u"] {
        let deck = format!("* Invalid transient\nV1 in 0 1\nR1 in 0 1k\n.TRAN {arguments}\n.END\n");
        let (_dir, _, directory) = produced(InputFormat::SimplisDeck, &deck)?;
        let output = directory.with_extension("raw");
        fs::write(&output, "existing output")?;
        assert!(
            run_bundle(&directory, &output, true, Some(RawFormat::Ascii), None).is_err(),
            "{arguments}"
        );
        assert_eq!(fs::read(output)?, b"existing output");
    }
    Ok(())
}

#[test]
fn prepared_bsim3_occurrence_executes_and_missing_recipe_is_atomic() -> anyhow::Result<()> {
    let (_dir, bundle, directory) = produced_with_options(
        InputFormat::HspiceDeck,
        "* BSIM3\n.model n nmos level=53 version=3.3 vth0=.5\nM1 d g 0 0 n L=1u W=5u\nVd d 0 1\nVg g 0 1.4\n.op\n.end\n",
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
    )?;
    assert_eq!(bundle.bsim3.occurrences.len(), 1);
    let (_, raw) = run(&directory)?;
    assert!(raw.plots[0].plot.value("i(vd)", 0).unwrap().re < -1e-7);
    let manifest = directory.join("manifest.json");
    let mut value: Value = serde_json::from_slice(&fs::read(&manifest)?)?;
    value["bsim3"] =
        json!({"models": {}, "options": {}, "occurrences": {}, "occurrence_order": []});
    fs::write(manifest, serde_json::to_vec(&value)?)?;
    let output = directory.with_extension("raw");
    let previous = fs::read(&output)?;
    assert!(run_bundle(&directory, &output, true, Some(RawFormat::Ascii), None).is_err());
    assert_eq!(fs::read(output)?, previous);
    Ok(())
}

// Vendor operating-point witnesses from ngspice-rs-preprocess b47bfb2,
// model-prepare-mos/tests/fixtures/ltspice-bsim3/{cases,physics}.tsv.
#[test]
fn ltspice_prepared_bsim3_matches_vendor_dc_witnesses() -> anyhow::Result<()> {
    for (family, sign) in [("NMOS", 1.0), ("PMOS", -1.0)] {
        // The vendor fixture uses the solver defaults: 27 °C and 1 pS gmin.
        let threshold = sign * 0.5;
        let gate = sign * 1.2;
        let deck = format!(
            "LTspice BSIM3 {family}\n.model n {family} LEVEL=7 VERSION=3.2.4 TOX=10n VTH0={threshold} U0=400 NCH=1e17\nM1 d g 0 0 n L=1u W=10u\nVd d 0 {sign}\nVg g 0 {gate}\n.op\n.end\n"
        );
        let (_dir, bundle, directory) = produced_with_options(
            InputFormat::LtspiceDeck,
            &deck,
            &Options {
                model_target: ModelTarget::PreparedSolverV1,
                ..Options::default()
            },
        )?;
        assert_eq!(bundle.bsim3.occurrences.len(), 1);
        let (_, raw) = run(&directory)?;
        let current = raw.plots[0].plot.value("i(vd)", 0).unwrap().re;
        close(current, -sign * 1.462_916_594_273_471e-4, 8e-12);
    }
    Ok(())
}

#[test]
fn malformed_and_incomplete_bundles_never_replace_existing_output() -> anyhow::Result<()> {
    let (_dir, _, directory) = produced(
        InputFormat::LtspiceDeck,
        "Divider\nV1 in 0 2\nR1 in out 1k\nR2 out 0 1k\n.op\n.end\n",
    )?;
    let path = directory.join("manifest.json");
    let original = fs::read(&path)?;
    let output = directory.with_extension("raw");
    fs::write(&output, "existing output")?;
    for (key, value) in [
        ("version", json!(0)),
        ("primary", json!("../outside.cir")),
        ("analysis_plan", Value::Null),
    ] {
        let mut malformed: Value = serde_json::from_slice(&original)?;
        malformed[key] = value;
        fs::write(&path, serde_json::to_vec(&malformed)?)?;
        assert!(
            run_bundle(&directory, &output, true, Some(RawFormat::Ascii), None).is_err(),
            "{key}"
        );
        assert_eq!(fs::read(&output)?, b"existing output");
    }
    fs::write(&path, original)?;
    let bundle = ngspice_rs_preprocess::bundle::read_bundle(&directory, &WorkBudget::default())?;
    fs::remove_file(directory.join(bundle.primary.filename))?;
    assert!(run_bundle(&directory, &output, true, Some(RawFormat::Ascii), None).is_err());
    assert_eq!(fs::read(output)?, b"existing output");
    Ok(())
}

#[test]
fn source_frontend_resolves_measurements_per_candidate_before_selection() -> anyhow::Result<()> {
    let (_dir, bundle, directory) = produced(
        InputFormat::LtspiceDeck,
        concat!(
            "Stepped output\n.param drive=2\nV1 in 0 {",
            "drive}\nR1 in out 1k\nR2 out 0 1k\n.step param drive list 2 4\n.tran 0 .002 0 .0001\n.save v(out)\n.meas peak MAX v(in)\n.meas tran twice PARAM='peak*2'\n.end\n"
        ),
    )?;
    assert!(bundle.analysis_plan.is_some());
    let (report, raw) = run(&directory)?;
    assert_eq!(report.plots.len(), 2);
    for (index, plot) in raw.plots.iter().enumerate() {
        let drive = [2., 4.][index];
        assert!(plot.plot.variable_index("v(in)").is_none());
        close(plot.plot.value("v(out)", 0).unwrap().re, drive / 2., 1e-10);
        let measurements = &report.plots[index].measurements;
        assert_eq!(measurements.len(), 2);
        close(measurements[0].value, drive, 1e-10);
        close(measurements[1].value, drive * 2., 1e-10);
    }
    Ok(())
}

#[test]
fn ambiguous_source_frontend_is_rejected_without_publishing() -> anyhow::Result<()> {
    let (_dir, _, directory) = produced(
        InputFormat::LtspiceDeck,
        "Ambiguous output\nV1 in 0 1\nR1 in 0 1k\n.op\n.tran 0 .002 0 .0001\n.meas peak MAX v(in)\n.end\n",
    )?;
    let output = directory.with_extension("raw");
    fs::write(&output, "existing output")?;
    let result = run_bundle(&directory, &output, true, Some(RawFormat::Ascii), None);
    assert!(result.is_err());
    assert_eq!(fs::read(output)?, b"existing output");
    Ok(())
}

#[test]
fn caller_work_budget_reaches_native_and_source_bound_bundles_atomically() -> anyhow::Result<()> {
    use ngspice_rs::analysis::TransientWorkBudget;
    for format in [InputFormat::NativeDeck, InputFormat::HspiceDeck] {
        let (_dir, _, directory) = produced(
            format,
            "Budget divider\nV1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n.tran 1n 100n 0 1n\n.end\n",
        )?;
        let output = directory.with_extension("raw");
        fs::write(&output, b"existing rawfile")?;
        let error = run_bundle(
            &directory,
            &output,
            true,
            Some(RawFormat::Ascii),
            Some(TransientWorkBudget::new(20)?),
        )
        .unwrap_err()
        .to_string();
        assert!(error.contains("work limit of 20"), "{format:?}: {error}");
        assert_eq!(fs::read(&output)?, b"existing rawfile");
        let binary = std::env::var_os("CARGO_BIN_EXE_spice-rs")
            .ok_or_else(|| anyhow::anyhow!("missing Cargo CLI executable"))?;
        let run = Command::new(binary)
            .args([
                "simulate-bundle",
                "--format",
                "ascii",
                "--transient-work-budget=30000000",
                "--output",
            ])
            .arg(&output)
            .arg(&directory)
            .output()?;
        assert!(
            run.status.success(),
            "{format:?}: {}",
            String::from_utf8_lossy(&run.stderr)
        );
        let raw = RawFile::load(&output)?;
        let plot = &raw.plots[0].plot;
        close(
            plot.value("time", plot.point_count() - 1).unwrap().re,
            100e-9,
            1e-18,
        );
        assert!(
            plot.column("v(out)")
                .unwrap()
                .iter()
                .all(|value| (value.re - 0.5).abs() < 1e-10)
        );
    }
    Ok(())
}

#[test]
fn simetrix_keep_is_additive_and_resolves_named_voltage_identity() -> anyhow::Result<()> {
    let deck = "Divider\nV1 in 0 2\nR1 in 17 1k\nR2 17 0 1k\n.op\n";
    let (_base_dir, _, baseline) = produced(InputFormat::SimetrixDeck, &format!("{deck}.end\n"))?;
    let (_, expected) = run(&baseline)?;
    for keep in [".KEEP 17", ".keep IN 17", ".KEEP 17 17\n.keep in"] {
        let (_dir, _, directory) =
            produced(InputFormat::SimetrixDeck, &format!("{deck}{keep}\n.end\n"))?;
        let (_, actual) = run(&directory)?;
        let actual = &actual.plots[0].plot;
        let expected = &expected.plots[0].plot;
        assert_eq!(actual.variables(), expected.variables());
        close(actual.value("v(17)", 0).unwrap().re, 1., 1e-10);
        close(actual.value("v(in)", 0).unwrap().re, 2., 1e-10);
        close(actual.value("i(v1)", 0).unwrap().re, -0.001, 1e-12);
    }
    Ok(())
}

#[test]
fn simetrix_keep_rejects_unbound_and_unqualified_signals() -> anyhow::Result<()> {
    let deck = "Divider\nV1 in 0 2\nR1 in out 1k\nR2 out 0 1k\n.op\n";
    for (keep, expected) in [
        (".KEEP absent", "unbound source retention voltage"),
        (".KEEP /INTERNAL", "exact voltage signal name"),
        (".KEEP ^out*", "exact voltage signal name"),
        (".KEEP out *V", "exact voltage signal name"),
        (".KEEP X1.**I", "exact voltage signal name"),
        (".KEEP R1#P", "unqualified .KEEP signal"),
    ] {
        let (_dir, _, directory) =
            produced(InputFormat::SimetrixDeck, &format!("{deck}{keep}\n.end\n"))?;
        let output = directory.with_extension("raw");
        let error = run_bundle(&directory, &output, true, Some(RawFormat::Ascii), None)
            .unwrap_err()
            .to_string();
        assert!(error.contains(expected), "{keep}: {error}");
        assert!(!output.exists(), "{keep}");
    }
    Ok(())
}

#[test]
fn simetrix_keep_binds_expanded_voltage_occurrences() -> anyhow::Result<()> {
    let (_dir, _, directory) = produced(
        InputFormat::SimetrixDeck,
        "Two dividers\nV1 a 0 2\nV2 b 0 4\nX1 a 0 divider\nX2 b 0 divider\n.subckt divider p n\nR1 p mid 1k\nR2 mid n 1k\n.ends\n.KEEP X1.mid X2.mid\n.op\n.end\n",
    )?;
    let (_, raw) = run(&directory)?;
    let plot = &raw.plots[0].plot;
    close(plot.value("v(x1.mid)", 0).unwrap().re, 1., 1e-10);
    close(plot.value("v(x2.mid)", 0).unwrap().re, 2., 1e-10);
    close(plot.value("i(v2)", 0).unwrap().re, -0.002, 1e-12);
    Ok(())
}

#[test]
fn simetrix_graph_measurements_follow_analysis_and_index_order() -> anyhow::Result<()> {
    let deck = "Divider\nV1 in 0 2 AC 1\nR1 in 17 1k\nR2 17 0 1k\n.op\n.ac lin 3 100 300\n";
    let (_baseline, _, baseline) = produced(InputFormat::SimetrixDeck, &format!("{deck}.end\n"))?;
    let (_, expected) = run(&baseline)?;
    let graph = r#".GRAPH "real(:17/:in)" analysis="ac" measure[1]="Maximum(cv(%curve%))" measureLabel[1]="Maximum ratio" measure[0]="Mean1(cv(%curve%))" measureLabel[0]="Mean ratio"
.GRAPH "-:17" analysis="ac" measure[0]="Minimum(cv(%curve%))" measureLabel[0]="Complex magnitude"
.GRAPH "real(:17)" analysis="tran" measure[0]="unknown(cv(%curve%))"
.GRAPH "real(:17)" analysis="ac" disabled=true measure[0]="unknown(cv(%curve%))"
"#;
    let (_dir, _, directory) =
        produced(InputFormat::SimetrixDeck, &format!("{deck}{graph}.end\n"))?;
    let (report, actual) = run(&directory)?;
    assert_eq!(report.plots.len(), 2);
    assert_eq!(
        report.plots[0].measurements,
        [] as [ngspice_rs::analysis::Measurement; 0]
    );
    let results = &report.plots[1].measurements;
    assert_eq!(
        results
            .iter()
            .map(|result| result.name.as_str())
            .collect::<Vec<_>>(),
        ["Mean ratio", "Maximum ratio", "Complex magnitude"]
    );
    for result in results {
        close(result.value, 0.5, 1e-10);
    }
    assert_eq!(actual.plots.len(), expected.plots.len());
    for (actual, expected) in actual.plots.iter().zip(&expected.plots) {
        assert_eq!(actual.plot.variables(), expected.plot.variables());
        assert_eq!(actual.plot.cells(), expected.plot.cells());
    }
    Ok(())
}

#[test]
fn simetrix_graph_fixed_probe_is_inactive_only_for_inapplicable_analysis() -> anyhow::Result<()> {
    let graph = r#".GRAPH "db(:out/:in)" Curvelabel="Gain" analysis="ac" userid=Probe1$GAIN. MeasureSpec="Gain\sMargin\s(dB\sPlot)|0|0|0|0"
.post_process probe_measure Probe1$GAIN. Gain\sMargin\s(dB\sPlot)|0|0|0|0
"#;
    let deck = "Divider\nV1 in 0 2 AC 1\nR1 in out 1k\nR2 out 0 1k\n";
    let (_dir, _, directory) = produced(
        InputFormat::SimetrixDeck,
        &format!("{deck}{graph}.op\n.end\n"),
    )?;
    let (report, raw) = run(&directory)?;
    assert_eq!(
        report.plots[0].measurements,
        [] as [ngspice_rs::analysis::Measurement; 0]
    );
    close(raw.plots[0].plot.value("v(out)", 0).unwrap().re, 1., 1e-10);
    let (_dir, _, directory) = produced(
        InputFormat::SimetrixDeck,
        &format!("{deck}{graph}.op\n.ac lin 3 100 300\n.end\n"),
    )?;
    let output = directory.with_extension("raw");
    fs::write(&output, b"existing rawfile")?;
    let error = run_bundle(&directory, &output, true, Some(RawFormat::Ascii), None)
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("unqualified fixed-probe measurement"),
        "{error}"
    );
    assert!(error.contains("Probe1$GAIN."), "{error}");
    assert_eq!(fs::read(output)?, b"existing rawfile");
    Ok(())
}

#[test]
fn simetrix_graph_unbound_active_measurement_is_atomic() -> anyhow::Result<()> {
    let deck = "Divider\nV1 in 0 2 AC 1\nR1 in out 1k\nR2 out 0 1k\n.ac lin 3 100 300\n";
    for graph in [
        r#".GRAPH "real(:absent)" analysis=ac measure[0]="Mean1(cv(%curve%))""#,
        r#".GRAPH "GroupDelay(:out)" analysis=ac measure[0]="Mean1(cv(%curve%))""#,
        r#".GRAPH "real(:out)" analysis=ac measure[0]="unknown(cv(%curve%))""#,
    ] {
        let (_dir, _, directory) =
            produced(InputFormat::SimetrixDeck, &format!("{deck}{graph}\n.end\n"))?;
        let output = directory.with_extension("raw");
        fs::write(&output, b"existing rawfile")?;
        assert!(
            run_bundle(&directory, &output, true, Some(RawFormat::Ascii), None).is_err(),
            "{graph}"
        );
        assert_eq!(fs::read(output)?, b"existing rawfile");
    }
    Ok(())
}

#[test]
fn simetrix_graph_reduces_nonconstant_dc_curve() -> anyhow::Result<()> {
    let (_dir, _, directory) = produced(
        InputFormat::SimetrixDeck,
        r#"Swept divider
V1 in 0 0
R1 in out 1k
R2 out 0 1k
.dc V1 0 4 1
.GRAPH ":out" analysis="dc" measure[0]="Minimum(cv(%curve%))" measure[1]="Maximum(cv(%curve%))" measure[2]="Mean1(cv(%curve%))" measure[3]="PeakToPeak(cv(%curve%))"
.end
"#,
    )?;
    let (report, _) = run(&directory)?;
    let values = &report.plots[0].measurements;
    assert_eq!(values.len(), 4);
    for (measurement, expected) in values.iter().zip([0., 2., 1., 2.]) {
        close(measurement.value, expected, 1e-10);
    }
    Ok(())
}

#[test]
fn simetrix_graph_phase_tracks_multiple_turns_and_units() -> anyhow::Result<()> {
    // Four isolated RC stages, each has H = 1/(1+j*f/1000).
    // A decade sweep crosses the principal -180 degree boundary while
    // retaining a continuous phase approaching -360 degrees.
    let (_dir, _, directory) = produced(
        InputFormat::SimetrixDeck,
        include_str!("fixtures/simetrix_graph/phase.net"),
    )?;
    let (report, raw) = run(&directory)?;
    let result = &report.plots[0].measurements;
    assert_eq!(result.len(), 5);
    let frequency = raw.plots[0].plot.column("frequency").unwrap();
    let phase = |f: f64| -4. * (f / 1000.).atan();
    let minimum = phase(frequency[frequency.len() - 1].re);
    close(result[0].value, minimum.to_degrees(), 1e-8);
    close(result[1].value, minimum, 1e-10);
    let wrapped = frequency
        .into_iter()
        .map(|f| (phase(f.re).to_degrees() + 180.).rem_euclid(360.) - 180.)
        .fold(f64::NEG_INFINITY, f64::max);
    close(result[2].value, wrapped, 1e-8);
    let references = include_str!("fixtures/simetrix_graph/phase.tsv");
    assert_eq!(references.lines().count(), 3);
    for (measurement, row) in result.iter().zip(references.lines()) {
        let (_, reference) = row.split_once('\t').unwrap();
        let (expected, tolerance) = reference.split_once('\t').unwrap();
        close(measurement.value, expected.parse()?, tolerance.parse()?);
    }
    close(result[3].value, 0., 1e-8);
    close(result[4].value, 0., 1e-8);
    Ok(())
}

#[test]
fn simetrix_fixed_probe_reductions_match_vendor_and_source_order() -> anyhow::Result<()> {
    let (_dir, _, directory) = produced(
        InputFormat::SimetrixDeck,
        include_str!("fixtures/simetrix_graph/fixed-nonlinear.net"),
    )?;
    let (report, _) = run(&directory)?;
    let measurements = &report.plots[0].measurements;
    // Independently measured in SIMetrix 9.40d; the squared divider has
    // [0, .25, 1, 2.25, 4], so trapezoids give 1.375, not 1.5 or 4/3.
    let expected = [
        ("Mean", 1.375, None),
        ("Maximum", 4., Some(4.)),
        ("Peak To Peak", 4., None),
        ("Minimum", 0., Some(0.)),
    ];
    assert_eq!(measurements.len(), expected.len());
    for (measurement, (name, value, at)) in measurements.iter().zip(expected) {
        assert_eq!(measurement.name, name);
        close(measurement.value, value, 1e-10);
        match (measurement.at, at) {
            (Some(actual), Some(expected)) => close(actual, expected, 1e-10),
            (None, None) => {}
            _ => panic!("unexpected extremum position for {name}"),
        }
    }
    Ok(())
}

#[test]
fn simetrix_fixed_and_inline_measurements_share_graph_identity() -> anyhow::Result<()> {
    let deck = r#"Shared graph witness
V1 in 0 0
R1 in out 1k
R2 out 0 1k
.dc V1 0 4 1
.GRAPH ":out*:out" analysis=dc userid=Curve. measure[0]="Minimum(cv(%curve%))" measurelabel[0]="Inline minimum"
.post_process probe_measure Curve. Maximum|0|0|0|0
.GRAPH ":out" analysis=dc measure[0]="Maximum(cv(%curve%))" measurelabel[0]="Other curve"
.post_process probe_measure Curve. Mean|0|0|0|0
.end
"#;
    let (_dir, _, directory) = produced(InputFormat::SimetrixDeck, deck)?;
    let (report, _) = run(&directory)?;
    let measurements = &report.plots[0].measurements;
    assert_eq!(measurements.len(), 4);
    for (measurement, (name, value)) in measurements.iter().zip([
        ("Inline minimum", 0.),
        ("Maximum", 4.),
        ("Other curve", 2.),
        ("Mean", 1.375),
    ]) {
        assert_eq!(measurement.name, name);
        close(measurement.value, value, 1e-10);
    }
    // Unsupported options must not be reduced with guessed preprocessing.
    let (_dir, _, directory) = produced(
        InputFormat::SimetrixDeck,
        &deck.replace("Mean|0|0|0|0", "Mean|1|0|0|0"),
    )?;
    let output = directory.with_extension("raw");
    fs::write(&output, b"existing rawfile")?;
    let error = run_bundle(&directory, &output, true, Some(RawFormat::Ascii), None)
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("unqualified fixed-probe measurement"),
        "{error}"
    );
    assert_eq!(fs::read(output)?, b"existing rawfile");
    Ok(())
}

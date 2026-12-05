//! Process-level checks for `spice-rs simulate`: the exit-code contract, the
//! multi-analysis batch order and per-analysis output cards, the ASCII rawfile the command writes and the
//! temporary-file/rename guarantee that a failed run never leaves or destroys
//! the destination.
//!
//! The rawfiles are read back with the production ASCII reader and compared with
//! the committed C goldens variable by variable, by name. Nothing here
//! re-captures a golden.

use ngspice_conformance::arithmetic as oracle_math;

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use ngspice_rs::analysis::{PlotFlags, RawFile};

const VERSION: &str = env!("CARGO_PKG_VERSION");

fn workspace() -> PathBuf {
    ngspice_conformance::fixtures::workspace_root().unwrap()
}

fn fixture(name: &str) -> PathBuf {
    workspace()
        .join("conformance/netlists")
        .join(format!("{name}.cir"))
}

fn golden(name: &str) -> RawFile {
    RawFile::load(workspace().join(format!("conformance/golden/{name}.raw")))
        .expect("the committed golden parses")
}

/// A private scratch directory. `name` keeps concurrent tests apart.
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("spice-rs-simulate-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch directory");
    dir
}

/// Writes `text` as `deck.cir` inside `dir`.
fn write_deck(dir: &Path, text: &str) -> PathBuf {
    let path = dir.join("deck.cir");
    fs::write(&path, text).expect("write the deck");
    path
}

/// The names of everything in `dir`, sorted: a leftover temporary file shows up
/// here.
fn entries(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .expect("readable directory")
        .filter_map(Result::ok)
        .map(|entry| entry.file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

fn stdout(run: &Output) -> String {
    String::from_utf8_lossy(&run.stdout).into_owned()
}

fn stderr(run: &Output) -> String {
    String::from_utf8_lossy(&run.stderr).into_owned()
}

/// Runs `spice-rs simulate --output <output> <deck>`.
fn simulate(output: &Path, deck: &Path) -> Output {
    Command::new(
        std::env::var_os("CARGO_BIN_EXE_spice-rs").expect("Cargo supplies the test executable"),
    )
    .arg("simulate")
    .args(["--format", "ascii"])
    .arg("--output")
    .arg(output)
    .arg(deck)
    .output()
    .expect("run spice-rs")
}

/// Runs `spice-rs` with raw arguments.
fn cli(arguments: &[&str]) -> Output {
    Command::new(
        std::env::var_os("CARGO_BIN_EXE_spice-rs").expect("Cargo supplies the test executable"),
    )
    .args(arguments)
    .output()
    .expect("run spice-rs")
}

/// Compares a written rawfile with its committed C golden, variable by name.
///
/// The data must agree within `relative * |C| + absolute`; the plot name, the
/// flags and every variable's name, unit and real/complex flag must match
/// exactly.
fn assert_matches_golden(name: &str, written: &RawFile, relative: f64, absolute: f64) {
    assert_plots_match(name, written, &golden(name), relative, absolute);
}

/// [`assert_matches_golden`] against an explicit single-plot rawfile.
fn assert_plots_match(
    name: &str,
    written: &RawFile,
    committed: &RawFile,
    relative: f64,
    absolute: f64,
) {
    let want = committed.single_plot().expect("one golden plot");
    let got = written.single_plot().expect("one written plot");
    assert_eq!(got.plotname, want.plotname, "{name}: plot name");
    assert_eq!(got.flags(), want.flags(), "{name}: flags");
    assert_eq!(
        got.variable_count(),
        want.variable_count(),
        "{name}: columns"
    );
    assert_eq!(got.point_count(), want.point_count(), "{name}: points");
    assert_eq!(
        got.variables()
            .iter()
            .map(|variable| variable.name.as_str())
            .collect::<Vec<_>>(),
        want.variables()
            .iter()
            .map(|variable| variable.name.as_str())
            .collect::<Vec<_>>(),
        "{name}: column order must match the golden, not just the names"
    );
    for variable in want.variables() {
        let Some(index) = got.variable_index(&variable.name) else {
            panic!("{name}: the rawfile has no variable '{}'", variable.name);
        };
        assert_eq!(
            &got.variables()[index],
            variable,
            "{name}: metadata of '{}'",
            variable.name
        );
        let actual = got.column(&variable.name).expect("the column exists");
        let expected = want.column(&variable.name).expect("the column exists");
        for (point, (a, b)) in actual.iter().zip(&expected).enumerate() {
            assert!(
                (*a - *b).magnitude()
                    <= oracle_math::product_add(relative, b.magnitude(), absolute),
                "{name}: '{}' point {point}: {a} != {b}",
                variable.name
            );
        }
    }
}

#[test]
fn operating_point_matches_the_committed_golden() {
    let dir = scratch("op");
    let output = dir.join("op.raw");
    let run = simulate(&output, &fixture("rc_divider"));
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let report = stdout(&run);
    assert!(
        report.contains("analysis:  .op   DC operating point"),
        "{report}"
    );
    assert!(report.contains("variables: v(in) v(out) i(v1)"), "{report}");
    assert!(report.contains(&output.display().to_string()), "{report}");

    let written = RawFile::load(&output).expect("the command wrote a parseable rawfile");
    assert_eq!(written.plots[0].title, "RC divider, operating point");
    assert_eq!(
        written.plots[0].command,
        format!("ngspice-compatible spice-rs {VERSION} (Rust port), Build")
    );
    assert_eq!(
        written.plots[0].date.len(),
        24,
        "a ctime-style date: {}",
        written.plots[0].date
    );
    assert_matches_golden("rc_divider", &written, 1e-12, 1e-15);
    assert_eq!(
        entries(&dir),
        ["op.raw"],
        "no temporary file is left behind"
    );
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_forward_dc_sweep_writes_the_requested_grid() {
    let dir = scratch("dc-forward");
    let deck = write_deck(
        &dir,
        "rc divider dc sweep\nv1 in 0 dc 0\nr1 in out 1k\nr2 out 0 1k\n.dc v1 0 5 1\n.end\n",
    );
    let output = dir.join("forward.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    assert!(
        stdout(&run).contains("analysis:  .dc   DC sweep"),
        "{}",
        stdout(&run)
    );

    let written = RawFile::load(&output).expect("parses");
    let plot = written.single_plot().unwrap();
    assert_eq!(plot.plotname, "DC transfer characteristic");
    assert_eq!(plot.flags(), PlotFlags::Real);
    let names: Vec<&str> = plot.variables().iter().map(|v| v.name.as_str()).collect();
    // C's dctrcurv.c scale for a voltage-source sweep, as its rawfile names it.
    assert_eq!(names, ["v(v-sweep)", "v(in)", "v(out)", "i(v1)"]);
    assert_eq!(plot.point_count(), 6, "0, 1, 2, 3, 4 and 5 volts");
    for point in 0..plot.point_count() {
        let volts = plot.value("v(v-sweep)", point).unwrap().re;
        assert!(
            (volts - oracle_math::exact_integer(point).expect("reference integer fits binary64"))
                .abs()
                < 1e-12,
            "point {point}"
        );
        assert!((plot.value("v(in)", point).unwrap().re - volts).abs() < 1e-12);
        assert!((plot.value("v(out)", point).unwrap().re - volts / 2.0).abs() < 1e-12);
        assert!((plot.value("i(v1)", point).unwrap().re + volts / 2000.0).abs() < 1e-15);
    }
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_reverse_dc_sweep_descends_through_the_same_grid() {
    let dir = scratch("dc-reverse");
    let deck = write_deck(
        &dir,
        "rc divider dc sweep\nv1 in 0 dc 0\nr1 in out 1k\nr2 out 0 1k\n.dc v1 5 0 -1\n.end\n",
    );
    let output = dir.join("reverse.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));

    let written = RawFile::load(&output).expect("parses");
    let plot = written.single_plot().unwrap();
    let volts: Vec<f64> = plot
        .column("v(v-sweep)")
        .expect("the sweep column")
        .iter()
        .map(|value| value.re)
        .collect();
    assert_eq!(volts, [5.0, 4.0, 3.0, 2.0, 1.0, 0.0]);
    for (point, volts) in volts.iter().enumerate() {
        assert!((plot.value("v(out)", point).unwrap().re - volts / 2.0).abs() < 1e-12);
        assert!((plot.value("i(v1)", point).unwrap().re + volts / 2000.0).abs() < 1e-15);
    }
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_complex_ac_rawfile_matches_the_committed_golden() {
    let dir = scratch("ac");
    let output = dir.join("ac.raw");
    let run = simulate(&output, &fixture("rc_lowpass_ac"));
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    assert!(
        stdout(&run).contains("analysis:  .ac   AC small-signal"),
        "{}",
        stdout(&run)
    );

    let written = RawFile::load(&output).expect("parses");
    assert_eq!(written.single_plot().unwrap().flags(), PlotFlags::Complex);
    assert_matches_golden("rc_lowpass_ac", &written, 1e-10, 1e-12);
    // The complex ASCII form spells values as `re,im`, as `raw_write()` does.
    let text = fs::read_to_string(&output).unwrap();
    assert!(text.contains("Flags: complex"), "{text}");
    assert!(
        text.contains("1.000000000000000e+02,0.000000000000000e+00"),
        "{text}"
    );
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_plain_transient_runs_the_engine_default_and_matches_the_golden() {
    // An unadorned `.tran` is the companion trapezoidal/Gear-2 driver the engine
    // defaults to; the command must not reinterpret it as the diffsol backend.
    let dir = scratch("tran");
    let output = dir.join("tran.raw");
    let run = simulate(&output, &fixture("rc_transient"));
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let written = RawFile::load(&output).expect("parses");
    assert_matches_golden("rc_transient", &written, 1e-12, 1e-15);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn uic_and_ic_transients_prove_the_companion_driver_not_diffsol() {
    // `.tran uic` and instance `ic=` run in the companion driver. A successful
    // run here shows that `simulate` did not inject `backend=diffsol`, which is
    // now rejected as Unsupported.
    let dir = scratch("tran-uic");
    let output = dir.join("uic.raw");
    let run = simulate(&output, &fixture("rc_ic_uic_tran"));
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let written = RawFile::load(&output).expect("parses");
    assert_matches_golden("rc_ic_uic_tran", &written, 1e-12, 1e-15);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn an_explicit_diffsol_selection_is_honoured() {
    // The same circuit and `uic` as `rc_ic_uic_tran`, but with the removed
    // diffsol backend named on the card: the engine's Unsupported error must
    // reach the exit status.
    let dir = scratch("bdf-uic");
    let deck = write_deck(
        &dir,
        "uic on diffsol\nv1 in 0 dc 0\nr1 in out 1k\nc1 out 0 1u ic=2\n\
         .tran 10u 1m uic backend=diffsol method=bdf\n.end\n",
    );
    let output = dir.join("out.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    assert!(stderr(&run).contains("backend=diffsol"), "{}", stderr(&run));
    assert!(!output.exists());
    assert_eq!(entries(&dir), ["deck.cir"]);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_refused_analysis_combination_fails_without_writing_a_rawfile() {
    // Every analysis kind has a driver now; two `.sens` cards are refused
    // before anything runs (C shares one name filter between them).
    let dir = scratch("sens");
    let deck = write_deck(
        &dir,
        "sens deck\nv1 in 0 dc 1 ac 1\nr1 in out 1k\nc1 out 0 1u\n\
         .sens v(out)\n.sens v(in)\n.end\n",
    );
    let output = dir.join("sens.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    assert!(run.stdout.is_empty(), "{}", stdout(&run));
    assert!(
        stderr(&run).contains("more than one .sens card"),
        "{}",
        stderr(&run)
    );
    assert!(!output.exists(), "a failure writes no rawfile");
    assert_eq!(entries(&dir), ["deck.cir"]);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn an_unported_model_family_exits_three_and_writes_nothing() {
    let dir = scratch("hisim2");
    let deck = write_deck(
        &dir,
        "hisim2 deck\nv1 d 0 dc 1\nr1 d 0 1k\nm1 d d 0 0 nm w=10u l=1u\n\
         .model nm nmos level=68\n.op\n.end\n",
    );
    let output = dir.join("hisim2.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(3), "{}", stderr(&run));
    assert!(stderr(&run).contains("not yet ported"), "{}", stderr(&run));
    assert!(!output.exists());
    assert_eq!(entries(&dir), ["deck.cir"]);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_bsim3_operating_point_writes_its_rawfile() {
    let dir = scratch("bsim3");
    let deck = write_deck(
        &dir,
        "bsim3 deck\nv1 d 0 dc 1\nvg g 0 dc 2.5\n\
         m1 d g 0 0 nm w=10u l=1u\n.model nm nmos level=49\n.op\n.end\n",
    );
    let output = dir.join("bsim3.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    assert!(output.exists(), "{}", stderr(&run));
    fs::remove_dir_all(&dir).unwrap();
}

/// The plot names of a written rawfile, in file order.
fn plotnames(rawfile: &RawFile) -> Vec<&str> {
    rawfile
        .plots
        .iter()
        .map(|raw_plot| raw_plot.plot.plotname.as_str())
        .collect()
}

/// The variable names of one plot, in column order.
fn variable_names(plot: &ngspice_rs::analysis::Plot) -> Vec<&str> {
    plot.variables()
        .iter()
        .map(|variable| variable.name.as_str())
        .collect()
}

#[test]
fn a_multi_analysis_deck_writes_one_plot_per_analysis_in_c_batch_order() {
    // The deck lists `.tran .ac .op .dc`; ngspice batch mode runs `.ac .dc .op
    // .tran` (CKTdoJob walks analInfo[] in its fixed order), and so does the port.
    let dir = scratch("multi");
    let output = dir.join("multi.raw");
    let run = simulate(&output, &fixture("multi_analysis_rc"));
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let report = stdout(&run);
    assert!(
        report.contains("plots:     ac1 dc1 op1 tran1 (ngspice batch order)"),
        "{report}"
    );
    assert!(
        report.contains("(ngspice ASCII rawfile with 4 plots)"),
        "{report}"
    );
    let sections: Vec<usize> = ["[ac1]", "[dc1]", "[op1]", "[tran1]"]
        .iter()
        .map(|section| report.find(section).expect("one section per plot"))
        .collect();
    assert!(
        sections.windows(2).all(|pair| pair[0] < pair[1]),
        "{report}"
    );

    let written = RawFile::load(&output).expect("parses");
    let committed = golden("multi_analysis_rc");
    assert_eq!(plotnames(&written), plotnames(&committed));
    assert_eq!(
        plotnames(&written),
        [
            "AC Analysis",
            "DC transfer characteristic",
            "Operating Point",
            "Transient Analysis"
        ]
    );
    for raw_plot in &written.plots {
        assert_eq!(raw_plot.title, "Multi-analysis RC low-pass with load");
        assert!(
            raw_plot.command.starts_with("ngspice-compatible spice-rs "),
            "{raw_plot:?}"
        );
    }
    assert_eq!(written.plots[1].plot.variables()[0].name, "v(v-sweep)");
    for (index, (got, want)) in written.plots.iter().zip(&committed.plots).enumerate() {
        let (relative, absolute) = if got.plot.flags() == PlotFlags::Complex {
            (1e-10, 1e-12)
        } else {
            (1e-12, 1e-15)
        };
        let single = |raw_plot: &ngspice_rs::analysis::RawPlot| RawFile {
            plots: vec![raw_plot.clone()],
        };
        assert_plots_match(
            &format!("multi_analysis_rc plot {index}"),
            &single(got),
            &single(want),
            relative,
            absolute,
        );
    }
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn same_type_analyses_run_in_reverse_deck_order_with_c_plot_names() {
    // Measured with ngspice-47: two `.dc` cards run last-card-first (the job
    // list is built by prepending), and the plot counter that collision bumped
    // to 2 stays there, so the deck below lists `dc1 dc2 op2 tran2`. C prints a
    // `.print dc` table for both sweeps, and measures `.meas dc` on the plot
    // that ran last (`plot_cur`), i.e. the first card's 0..1 V sweep:
    // ngspice-47 reports `vmax = 5.00000e-01 at= 1.00000e+00` for this circuit.
    let dir = scratch("multi-same-type");
    let deck = write_deck(
        &dir,
        "two sweeps\nv1 in 0 dc 1 pulse(0 1 0 1u 1u 1m 2m)\nr1 in out 1k\nr2 out 0 1k\n\
         .tran 0.1m 0.5m\n.dc v1 0 1 0.5\n.op\n.dc v1 0 4 2\n\
         .print dc v(out)\n.meas dc vmax max v(out)\n.end\n",
    );
    let output = dir.join("same.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    assert!(
        stdout(&run).contains("plots:     dc1 dc2 op2 tran2 (ngspice batch order)"),
        "{}",
        stdout(&run)
    );
    let written = RawFile::load(&output).expect("parses");
    assert_eq!(
        plotnames(&written),
        [
            "DC transfer characteristic",
            "DC transfer characteristic",
            "Operating Point",
            "Transient Analysis"
        ]
    );
    let last_sweep = |plot: &ngspice_rs::analysis::Plot| {
        plot.value("v(v-sweep)", plot.point_count() - 1)
            .expect("a sweep column")
            .re
    };
    assert_eq!(
        last_sweep(&written.plots[0].plot),
        4.0,
        "the later card runs first"
    );
    assert_eq!(last_sweep(&written.plots[1].plot), 1.0);
    let report = stdout(&run);
    assert_eq!(
        report
            .matches("print: 2 vector(s): v(v-sweep) v(out)")
            .count(),
        2,
        "one table per dc plot: {report}"
    );
    assert_eq!(report.matches("vmax").count(), 1, "{report}");
    let measured = report.find("vmax").unwrap();
    assert!(
        report.find("[dc2]").unwrap() < measured && measured < report.find("[op2]").unwrap(),
        "the measurement belongs to the last dc plot: {report}"
    );
    assert!(
        report[measured..].contains("5.000000000000000e-1")
            || report[measured..].contains("5.000000000000000e-01"),
        "{report}"
    );
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn output_cards_apply_per_analysis_type() {
    let dir = scratch("multi-outputs");
    // `.save` narrows every plot; `.print ac` adds `vm(out)` to (and prints) the
    // ac plot only; `.measure` cards go to the plot of their own type and
    // `.four` to the transient plot.
    let deck = write_deck(
        &dir,
        "per-analysis outputs\nv1 in 0 dc 1 ac 1 pulse(0 1 0 10u 10u 490u 1m)\nr1 in out 1k\nc1 out 0 10n\n\
         .tran 10u 3m\n.ac lin 3 100 1k\n.op\n\
         .save v(out)\n.print ac vm(out)\n\
         .meas tran tmax max v(out)\n.meas ac gain find vm(out) at=100\n\
         .four 1k v(out)\n.end\n",
    );
    let output = dir.join("outputs.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let written = RawFile::load(&output).expect("parses");
    assert_eq!(
        plotnames(&written),
        ["AC Analysis", "Operating Point", "Transient Analysis"]
    );
    assert_eq!(
        variable_names(&written.plots[0].plot),
        ["frequency", "v(out)", "vm(out)"]
    );
    assert_eq!(variable_names(&written.plots[1].plot), ["v(out)"]);
    assert_eq!(variable_names(&written.plots[2].plot), ["time", "v(out)"]);

    let report = stdout(&run);
    let ac = report.find("[ac1]").expect("the ac section");
    let op = report.find("[op1]").expect("the op section");
    let tran = report.find("[tran1]").expect("the tran section");
    let only_in = |needle: &str, from: usize, to: usize| {
        let at = report
            .find(needle)
            .unwrap_or_else(|| panic!("{needle}: {report}"));
        assert!(
            from < at && at < to,
            "{needle} belongs to its own plot: {report}"
        );
        assert_eq!(report.matches(needle).count(), 1, "{needle}: {report}");
    };
    only_in("print: 2 vector(s): frequency vm(out)", ac, op);
    only_in("gain", ac, op);
    only_in("tmax", tran, report.len());
    only_in("four: 1 analysis(es)", tran, report.len());
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_failing_later_analysis_publishes_nothing_from_the_earlier_ones() {
    let dir = scratch("multi-atomic");
    let output = dir.join("keep.raw");
    let base = "atomic\nv1 in 0 dc 1 ac 1 pulse(0 1 0 1u 1u 1m 2m)\nr1 in out 1k\nc1 out 0 1u\n\
                .op\n.ac lin 3 100 1k\n";
    for (extra, status, message) in [
        // `.tran` runs last and exhausts its work budget after `.ac` and `.op`
        // succeeded.
        (".tran 1u 1m maxsteps=3\n", 2, "work limit"),
        // A measurement of the last plot fails after every analysis ran.
        (
            ".tran 10u 1m\n.meas tran late find v(out) at=5\n",
            2,
            "outside the time range",
        ),
        // A refused analysis combination fails before anything runs.
        (".sens v(out)\n.sens v(in)\n", 2, "more than one .sens card"),
        // Output cards naming an analysis the deck does not run.
        (".print dc v(out)\n", 2, "names a different analysis"),
        (
            ".meas tran x max v(out)\n",
            2,
            "the card names a .tran measurement",
        ),
        (".four 1k v(out)\n", 2, "transforms a .tran result"),
    ] {
        fs::write(&output, "PREVIOUS CONTENT\n").unwrap();
        let deck = write_deck(&dir, &format!("{base}{extra}.end\n"));
        let run = simulate(&output, &deck);
        assert_eq!(run.status.code(), Some(status), "{extra}: {}", stderr(&run));
        assert!(stdout(&run).is_empty(), "{extra}: {}", stdout(&run));
        assert!(stderr(&run).contains(message), "{extra}: {}", stderr(&run));
        assert_eq!(fs::read_to_string(&output).unwrap(), "PREVIOUS CONTENT\n");
        assert_eq!(entries(&dir), ["deck.cir", "keep.raw"], "{extra}");
    }
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_deck_without_an_analysis_is_an_input_failure() {
    let dir = scratch("no-analysis");
    let deck = write_deck(&dir, "no analysis\nv1 in 0 dc 1\nr1 out 0 1k\n.end\n");
    let output = dir.join("out.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    assert!(
        stderr(&run).contains("requests no analysis"),
        "{}",
        stderr(&run)
    );
    for kind in ngspice_rs::analysis::driver::DRIVERS {
        assert!(stderr(&run).contains(&format!(".{}", kind.as_str())));
    }
    assert!(!output.exists());
    assert_eq!(entries(&dir), ["deck.cir"]);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_numerical_failure_preserves_the_destination() {
    let dir = scratch("numerical");
    // Two ideal voltage sources across the same nodes: the MNA matrix is
    // singular, so the run fails after a successful parse.
    let deck = write_deck(
        &dir,
        "singular\nv1 a 0 dc 1\nv2 a 0 dc 2\nr1 a 0 1k\n.op\n.end\n",
    );
    let output = dir.join("keep.raw");
    fs::write(&output, "PREVIOUS CONTENT\n").unwrap();
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    assert!(
        stderr(&run).to_lowercase().contains("singular"),
        "{}",
        stderr(&run)
    );
    assert_eq!(fs::read_to_string(&output).unwrap(), "PREVIOUS CONTENT\n");
    assert_eq!(entries(&dir), ["deck.cir", "keep.raw"]);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_missing_output_directory_is_an_output_failure() {
    let dir = scratch("missing-directory");
    let output = dir.join("missing").join("out.raw");
    let run = simulate(&output, &fixture("rc_divider"));
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    assert!(
        stderr(&run).contains("output directory"),
        "{}",
        stderr(&run)
    );
    assert!(!output.exists());
    assert_eq!(entries(&dir), Vec::<String>::new(), "nothing is created");
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_successful_run_replaces_an_existing_destination() {
    let dir = scratch("overwrite");
    let output = dir.join("out.raw");
    fs::write(&output, "PREVIOUS CONTENT\n").unwrap();
    let first = simulate(&output, &fixture("rc_divider"));
    assert_eq!(first.status.code(), Some(0), "{}", stderr(&first));
    assert!(
        fs::read_to_string(&output)
            .unwrap()
            .starts_with("Title: RC divider, operating point")
    );
    let second = simulate(&output, &fixture("rc_lowpass_ac"));
    assert_eq!(second.status.code(), Some(0), "{}", stderr(&second));
    let text = fs::read_to_string(&output).unwrap();
    assert!(text.starts_with("Title: RC low-pass, AC sweep"), "{text}");
    assert!(text.contains("Flags: complex"), "{text}");
    assert_eq!(entries(&dir), ["out.raw"]);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_output_flag_also_takes_an_equals_form() {
    let dir = scratch("equals-form");
    let output = dir.join("out.raw");
    let argument = format!("--output={}", output.display());
    let deck = fixture("rc_divider");
    let run = cli(&["simulate", &argument, deck.to_str().unwrap()]);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    assert!(RawFile::load(&output).is_ok(), "the rawfile was written");
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn usage_errors_exit_one_and_print_the_usage() {
    for arguments in [
        vec!["simulate", "deck.cir"],
        vec!["simulate", "--output"],
        vec!["simulate", "--output", "", "deck.cir"],
        vec!["simulate", "--output=", "deck.cir"],
        vec![
            "simulate", "--output", "a.raw", "--output", "b.raw", "deck.cir",
        ],
        vec!["--output", "a.raw", "deck.cir"],
        vec!["cards", "--output", "a.raw", "deck.cir"],
    ] {
        let run = cli(&arguments);
        assert_eq!(
            run.status.code(),
            Some(1),
            "{arguments:?}: {}",
            stderr(&run)
        );
        assert!(run.stdout.is_empty(), "{arguments:?}");
        assert!(
            stderr(&run).contains("USAGE:"),
            "{arguments:?}: {}",
            stderr(&run)
        );
    }
}

#[test]
fn the_help_text_documents_simulate_and_the_exit_codes() {
    let run = cli(&["--help"]);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let text = stdout(&run);
    assert!(text.contains("simulate (--output <path>)"), "{text}");
    assert!(text.contains("--output <path>"), "{text}");
    assert!(text.contains("also --output=<path>"), "{text}");
    assert!(
        text.contains("2 deck could not be read, simulation,"),
        "{text}"
    );
    assert!(text.contains("3 not ported yet"), "{text}");
}

/// The rawfile text without the `Date:` header, which is the write time.
fn without_date(text: &str) -> String {
    text.lines()
        .filter(|line| !line.starts_with("Date:"))
        .collect::<Vec<_>>()
        .join("\n")
}

/// One value spelled the way the ASCII rawfile spells it.
fn spelled(value: ngspice_rs::primitives::Complex, complex: bool) -> String {
    let real = ngspice_rs::primitives::format_spice_number(value.re);
    if complex {
        format!(
            "{real},{}",
            ngspice_rs::primitives::format_spice_number(value.im)
        )
    } else {
        real
    }
}

#[test]
fn save_narrows_an_operating_point_to_the_requested_vectors_in_request_order() {
    let dir = scratch("save-op");
    let deck = write_deck(
        &dir,
        "rc divider, selected\nv1 in 0 dc 5\nr1 in out 1k\nr2 out 0 1k\n.op\n\
         .save v(out) i(v1) v(in,out) v(0,out) v(out)\n.end\n",
    );
    let output = dir.join("op.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let report = stdout(&run);
    // Request order, the duplicate collapsed, and no invented vectors.
    assert!(
        report.contains("variables: v(out) i(v1) v(in,out) v(0,out)"),
        "{report}"
    );
    assert!(
        !report.contains("print:"),
        "a deck without .print has no table: {report}"
    );

    let written = RawFile::load(&output).expect("parses");
    let plot = written.single_plot().unwrap();
    let names: Vec<&str> = plot.variables().iter().map(|v| v.name.as_str()).collect();
    assert_eq!(names, ["v(out)", "i(v1)", "v(in,out)", "v(0,out)"]);
    let want = golden("rc_divider").single_plot().unwrap().clone();
    // Values still come from the driver, addressed by name.
    assert_eq!(plot.value("v(out)", 0), want.value("v(out)", 0));
    assert_eq!(plot.value("v(in)", 0), None, "v(in) was not requested");
    // A voltage difference, and ground as a terminal.
    assert_eq!(
        plot.value("v(in,out)", 0),
        Some(ngspice_rs::primitives::Complex::real(2.5))
    );
    assert_eq!(
        plot.value("v(0,out)", 0),
        Some(ngspice_rs::primitives::Complex::real(-2.5))
    );
    // The golden's sign convention survives selection: i(v1) is the current
    // into the positive terminal, so 5 V across 2 k is -2.5 mA.
    assert_eq!(
        plot.value("i(v1)", 0),
        Some(ngspice_rs::primitives::Complex::real(-2.5e-3))
    );
    assert_eq!(entries(&dir), ["deck.cir", "op.raw"]);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn save_all_writes_exactly_the_default_rawfile() {
    let dir = scratch("save-all");
    let plain = write_deck(
        &dir,
        "rc divider, operating point\nv1 in 0 dc 5\nr1 in out 1k\nr2 out 0 1k\n.op\n.end\n",
    );
    let with_all = dir.join("all.cir");
    fs::write(
        &with_all,
        "rc divider, operating point\nv1 in 0 dc 5\nr1 in out 1k\nr2 out 0 1k\n.op\n.save all v(out)\n.end\n",
    )
    .unwrap();
    let default = dir.join("default.raw");
    let selected = dir.join("all.raw");
    let run = simulate(&default, &plain);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let run = simulate(&selected, &with_all);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    // `.save all` keeps the driver's whole set, so only the date may differ.
    assert_eq!(
        without_date(&fs::read_to_string(&default).unwrap()),
        without_date(&fs::read_to_string(&selected).unwrap()),
        "'.save all' must not reorder, rename or drop a vector"
    );
    assert_eq!(
        entries(&dir),
        ["all.cir", "all.raw", "deck.cir", "default.raw"]
    );
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_dc_print_card_selects_and_prints_the_requested_vectors() {
    let dir = scratch("print-dc");
    let deck = write_deck(
        &dir,
        "rc divider dc sweep\nv1 in 0 dc 0\nr1 in out 1k\nr2 out 0 1k\n.dc v1 0 5 1\n\
         .print dc v(out) i(v1)\n.end\n",
    );
    let output = dir.join("dc.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let report = stdout(&run);
    assert!(
        report.contains("variables: v(v-sweep) v(out) i(v1)"),
        "a sweep keeps its scale column first: {report}"
    );
    assert!(
        report.contains("print: 3 vector(s): v(v-sweep) v(out) i(v1)"),
        "{report}"
    );
    assert!(
        report.contains("values: real with 15 fractional digits"),
        "{report}"
    );
    assert!(
        report.contains("  point  v(v-sweep)  v(out)  i(v1)"),
        "{report}"
    );

    let written = RawFile::load(&output).expect("parses");
    let plot = written.single_plot().unwrap();
    assert_eq!(plot.variable_count(), 3);
    assert_eq!(plot.point_count(), 6);
    for point in 0..plot.point_count() {
        let volts = plot.value("v(v-sweep)", point).unwrap().re;
        // The table spells the values exactly as the rawfile does.
        for (name, value) in [
            ("v(v-sweep)", plot.value("v(v-sweep)", point).unwrap()),
            ("v(out)", plot.value("v(out)", point).unwrap()),
            ("i(v1)", plot.value("i(v1)", point).unwrap()),
        ] {
            let row = format!("{point:>7}  ");
            let column = report
                .lines()
                .find(|line| line.starts_with(&row))
                .unwrap_or_else(|| panic!("row {point} in {report}"));
            assert!(
                column.contains(&spelled(value, false)),
                "{name} at point {point}: {column}"
            );
        }
        assert!((plot.value("v(out)", point).unwrap().re - volts / 2.0).abs() < 1e-12);
        assert!((plot.value("i(v1)", point).unwrap().re + volts / 2000.0).abs() < 1e-15);
    }
    fs::remove_dir_all(&dir).unwrap();
}

/// ngspice's own decks name source currents with C's canonical branch-vector
/// spelling, `<source>#branch` (`CKTmkCur`; `copynode()` in `breakp2.c` maps it
/// to the `i(<source>)` row). GitHub #162: the alias has to resolve in `.save`
/// and `.print`, and the written column keeps the spelling that was asked, as
/// C's `.print` header does.
#[test]
fn a_branch_vector_request_is_an_alias_of_i_source() {
    let dir = scratch("print-branch");
    let deck = write_deck(
        &dir,
        "rc divider dc sweep with branch vectors\nv1 in 0 dc 0\nr1 in out 1k\nr2 out 0 1k\n\
         .dc v1 0 5 1\n.print dc v(out) v1#branch v1#Branch\n\
         .save v(out) v1#branch\n.end\n",
    );
    let output = dir.join("branch.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let report = stdout(&run);
    // The alias keeps the request spelling, and a `.print` duplicate of a
    // `.save` request collapses to one column (`Selection::resolve`).
    assert!(
        report.contains("variables: v(v-sweep) v(out) v1#branch"),
        "{report}"
    );

    let written = RawFile::load(&output).expect("parses");
    let plot = written.single_plot().unwrap();
    assert_eq!(plot.variable_count(), 3);
    for point in 0..plot.point_count() {
        let volts = plot.value("v(v-sweep)", point).unwrap().re;
        let current = plot.value("v1#branch", point).unwrap().re;
        assert!(plot.value("i(v1)", point).is_none(), "alias is one column");
        // The divider draws `v / 2k` from the source, and C's branch vector is
        // positive from the first terminal to the second.
        assert!((current + volts / 2000.0).abs() < 1e-15, "{current}");
        assert!((plot.value("v(out)", point).unwrap().re - volts / 2.0).abs() < 1e-12);
    }
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn an_ac_print_card_prints_the_complex_components() {
    let dir = scratch("print-ac");
    // The same circuit and sweep as the committed `rc_lowpass_ac` golden, with
    // the AC components the C reference prints spelled out.
    let deck = write_deck(
        &dir,
        "RC low-pass, AC sweep\nv1 in 0 dc 0 ac 1\nr1 in out 1k\nc1 out 0 1u\n\
         .ac lin 3 100 1k\n.print ac v(out) vm(out) vp(out) vdb(out) i(v1)\n.end\n",
    );
    let output = dir.join("ac.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let report = stdout(&run);
    assert!(
        report.contains("print: 6 vector(s): frequency v(out) vm(out) vp(out) vdb(out) i(v1)"),
        "{report}"
    );
    assert!(
        report.contains("complex as `re,im` with 15 fractional digits"),
        "the table states the convention it prints: {report}"
    );

    let written = RawFile::load(&output).expect("parses");
    let plot = written.single_plot().unwrap();
    assert_eq!(plot.flags(), PlotFlags::Complex);
    let names: Vec<&str> = plot.variables().iter().map(|v| v.name.as_str()).collect();
    assert_eq!(
        names,
        [
            "frequency",
            "v(out)",
            "vm(out)",
            "vp(out)",
            "vdb(out)",
            "i(v1)"
        ]
    );
    // The computed components are real vectors inside a complex plot, so the
    // rawfile writes them as `re,0.0` and the text table spells them `re`.
    assert!(plot.variables()[2].is_real);
    assert_eq!(plot.variables()[3].unit, "phase");
    assert_eq!(plot.variables()[4].unit, "db");
    for point in 0..plot.point_count() {
        let out = plot.value("v(out)", point).unwrap();
        let magnitude = out.magnitude();
        assert!((plot.value("vm(out)", point).unwrap().re - magnitude).abs() < 1e-15);
        assert!(plot.value("vr(out)", point).is_none());
        let phase = plot.value("vp(out)", point).unwrap().re;
        assert!((phase - out.im.atan2(out.re)).abs() < 1e-15);
        assert!(
            (oracle_math::sub_product(
                plot.value("vdb(out)", point).unwrap().re,
                20.0,
                magnitude.log10()
            ))
            .abs()
                < 1e-12
        );
    }
    // The selected columns still reproduce the committed C golden's data.
    let want = golden("rc_lowpass_ac").single_plot().unwrap().clone();
    for name in ["frequency", "v(out)", "i(v1)"] {
        let got = plot.column(name).expect("selected");
        let expected = want.column(name).expect("the golden has it");
        for (point, (a, b)) in got.iter().zip(&expected).enumerate() {
            assert!(
                (*a - *b).magnitude() <= oracle_math::product_add(1e-10, b.magnitude(), 1e-12),
                "{name} at point {point}: {a} != {b}"
            );
        }
    }
    // The C golden pins the physical values (C: vm(out) = 8.467330e-01 and
    // vp(out) = -5.60982e-01 rad at 100 Hz).
    assert!((plot.value("vm(out)", 0).unwrap().re - 0.846_733_0).abs() < 1e-6);
    assert!((plot.value("vp(out)", 0).unwrap().re + 0.560_982_1).abs() < 1e-6);
    assert!((plot.value("vdb(out)", 0).unwrap().re + 1.445_070_1).abs() < 1e-6);
    // And the table prints the computed components: a component that is real at
    // every point is one number (the rawfile spells that column `re,0.0`).
    assert!(
        report.contains(&spelled(plot.value("vm(out)", 0).unwrap(), false)),
        "{report}"
    );
    assert!(
        report.contains(&spelled(plot.value("v(out)", 0).unwrap(), true)),
        "{report}"
    );
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_save_card_and_a_print_card_combine_and_the_analysis_must_match() {
    let dir = scratch("save-print");
    let deck = write_deck(
        &dir,
        "rc divider, op and print\nv1 in 0 dc 5\nr1 in out 1k\nr2 out 0 1k\n.op\n\
         .save v(in)\n.print op v(out)\n.end\n",
    );
    let output = dir.join("out.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let report = stdout(&run);
    // The written set is the union in C's `dbs` order; the table is what
    // `.print` asked for.
    assert!(report.contains("variables: v(in) v(out)"), "{report}");
    assert!(report.contains("print: 1 vector(s): v(out)"), "{report}");
    assert!(
        !report.contains("print: 2 vector(s)"),
        "the table is the .print set, not the whole selection: {report}"
    );

    // A `.print` card for an analysis this run is not can never be honoured.
    let wrong = write_deck(
        &dir,
        "rc divider, wrong print\nv1 in 0 dc 5\nr1 out 0 1k\n.op\n.print dc v(out)\n.end\n",
    );
    let run = simulate(&output, &wrong);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    assert!(
        stderr(&run).contains("names a different analysis"),
        "{}",
        stderr(&run)
    );
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_print_card_with_all_prints_every_vector_the_run_produced() {
    // `all` on a `.print` card is C's "print everything": the table must list
    // the run's vectors and print their values, not claim zero vectors.
    let dir = scratch("print-all");
    let deck = write_deck(
        &dir,
        "rc divider, print all\nv1 in 0 dc 5\nr1 in out 1k\nr2 out 0 1k\n.op\n\
         .print op all\n.end\n",
    );
    let output = dir.join("out.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let report = stdout(&run);
    assert!(
        report.contains("print: 3 vector(s): v(in) v(out) i(v1)"),
        "{report}"
    );
    assert!(!report.contains("<none>"), "{report}");
    // The values are the ones the rawfile got, with the current's C sign.
    assert!(report.contains("2.500000000000000e+00"), "{report}");
    assert!(report.contains("-2.500000000000000e-03"), "{report}");
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn an_unresolvable_save_card_fails_before_anything_is_published() {
    let dir = scratch("save-missing");
    let deck = write_deck(
        &dir,
        "rc divider, missing vector\nv1 in 0 dc 5\nr1 out 0 1k\n.op\n.save v(nosuch)\n.end\n",
    );
    let output = dir.join("keep.raw");
    fs::write(&output, "PREVIOUS CONTENT\n").unwrap();
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    assert!(run.stdout.is_empty(), "{}", stdout(&run));
    let stderr = stderr(&run);
    assert!(stderr.contains("v(nosuch)"), "{stderr}");
    assert!(stderr.contains("deck.cir:5:7"), "{stderr}");
    assert_eq!(fs::read_to_string(&output).unwrap(), "PREVIOUS CONTENT\n");
    assert_eq!(entries(&dir), ["deck.cir", "keep.raw"]);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn unsupported_and_malformed_selections_fail_explicitly() {
    let dir = scratch("save-unsupported");
    let cases = [
        ("@r1[unknown]", 3, "device observation"),
        ("vm(out)", 2, "needs a complex plot"),
        ("v(a,a)", 2, "identically zero"),
        ("power(v1)", 2, "unknown vector request"),
    ];
    for (card, status, message) in cases {
        let deck = write_deck(
            &dir,
            &format!(
                "rc divider, unsupported\nv1 in 0 dc 5\nr1 in out 1k\nr2 out 0 1k\n.op\n.save {card}\n.end\n"
            ),
        );
        let output = dir.join("keep.raw");
        fs::write(&output, "PREVIOUS CONTENT\n").unwrap();
        let run = simulate(&output, &deck);
        assert_eq!(run.status.code(), Some(status), "{card}: {}", stderr(&run));
        assert!(run.stdout.is_empty(), "{card}: {}", stdout(&run));
        assert!(stderr(&run).contains(message), "{card}: {}", stderr(&run));
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            "PREVIOUS CONTENT\n",
            "{card}: the destination survives"
        );
    }
    assert_eq!(entries(&dir), ["deck.cir", "keep.raw"]);
    fs::remove_dir_all(&dir).unwrap();
}

/// The `.measure` cards of a deck, evaluated over the full plot.
///
/// The measurement block is appended after the report (and after a `.print`
/// table), and a measurement never changes the written rawfile: this test
/// compares the rawfiles of the same deck with and without `.measure`.
#[test]
fn a_measure_card_is_measured_over_the_full_plot_and_leaves_the_rawfile_alone() {
    let dir = scratch("measure-tran");
    let deck = write_deck(
        &dir,
        "rc delay\nv1 in 0 pulse(0 1 0 1n 1n 1 2)\nr1 in out 1k\nc1 out 0 1u\n.tran 1u 5m\n\
         .meas tran tdelay trig v(in) val=0.5 rise=1 targ v(out) val=0.5 rise=1\n\
         .meas tran vavg avg v(out) from=0 to=5m\n.end\n",
    );
    let output = dir.join("with.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let report = stdout(&run);
    assert!(
        report.contains("measure: 2 result(s), evaluated on the full plot"),
        "{report}"
    );
    // The RC delay is R*C*ln(2) = 6.93147e-4 s, and the average of the rising
    // exponential over [0, 5ms] is (5m - RC*(1 - e^-5))/5m = 8.01347e-1 V.
    assert!(
        report.contains("tdelay              =  6.93147"),
        "{report}"
    );
    assert!(
        report.contains("vavg                =  8.01347"),
        "{report}"
    );
    assert!(
        report.contains("targ="),
        "the delay echoes both events: {report}"
    );

    let without = dir.join("without.cir");
    fs::write(
        &without,
        "rc delay\nv1 in 0 pulse(0 1 0 1n 1n 1 2)\nr1 in out 1k\nc1 out 0 1u\n.tran 1u 5m\n.end\n",
    )
    .unwrap();
    let plain = dir.join("without.raw");
    let run = simulate(&plain, &without);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    assert!(
        !stdout(&run).contains("measure:"),
        "a deck without .measure keeps today's report: {}",
        stdout(&run)
    );
    assert_eq!(
        without_date(&fs::read_to_string(&output).unwrap()),
        without_date(&fs::read_to_string(&plain).unwrap()),
        "a .measure card must not change the written rawfile"
    );
    assert_eq!(
        entries(&dir),
        ["deck.cir", "with.raw", "without.cir", "without.raw"]
    );
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_measured_operand_the_output_selection_dropped_is_still_measurable() {
    let dir = scratch("measure-hidden");
    let deck = write_deck(
        &dir,
        "rc delay, measured but not written\nv1 in 0 pulse(0 1 0 1n 1n 1 2)\nr1 in out 1k\n\
         c1 out 0 1u\n.tran 1u 5m\n.save v(in)\n.meas tran vout_max max v(out)\n.end\n",
    );
    let output = dir.join("tran.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let report = stdout(&run);
    assert!(report.contains("variables: time v(in)"), "{report}");
    assert!(
        report.contains("vout_max            =  9.93262"),
        "the measurement reads the full plot: {report}"
    );
    let written = RawFile::load(&output).expect("parses");
    let plot = written.single_plot().unwrap();
    assert_eq!(plot.value("v(out)", 0), None, "v(out) was not written");
    assert!(plot.value("v(in)", 0).is_some());
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_failed_or_unsupported_measurement_publishes_nothing() {
    let dir = scratch("measure-fail");
    // The destination must survive, exactly as it does for a bad `.save`.
    let output = dir.join("keep.raw");
    for (card, status, message) in [
        (
            ".meas tran vat find v(out) at=1",
            2,
            "is outside the time range",
        ),
        (".meas tran x when v(out)=2", 2, "no first crossing"),
        (".meas tran x frobnicate v(out)", 2, "no such measurement"),
        (
            ".meas dc x max v(out)",
            2,
            "the card names a .dc measurement",
        ),
        (".meas tran x avg v(out) to=0", 2, "has no width"),
    ] {
        let deck = write_deck(
            &dir,
            &format!(
                "rc delay\nv1 in 0 pulse(0 1 0 1n 1n 1 2)\nr1 in out 1k\nc1 out 0 1u\n\
                 .tran 1u 5m\n{card}\n.end\n"
            ),
        );
        fs::write(&output, "PREVIOUS CONTENT\n").unwrap();
        let run = simulate(&output, &deck);
        assert_eq!(run.status.code(), Some(status), "{card}: {}", stderr(&run));
        assert!(run.stdout.is_empty(), "{card}: {}", stdout(&run));
        assert!(stderr(&run).contains(message), "{card}: {}", stderr(&run));
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            "PREVIOUS CONTENT\n",
            "{card}: the destination survives"
        );
    }
    assert_eq!(entries(&dir), ["deck.cir", "keep.raw"]);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_later_failing_measure_card_publishes_none_of_the_other_results() {
    // Atomicity: the first and third cards are valid and the second fails, so a
    // partial-publish regression would leak their values to stdout.
    let dir = scratch("measure-partial");
    let output = dir.join("keep.raw");
    let deck = write_deck(
        &dir,
        "rc delay\nv1 in 0 pulse(0 1 0 1n 1n 1 2)\nr1 in out 1k\nc1 out 0 1u\n\
         .tran 1u 5m\n.print tran v(in)\n.meas tran first max v(out)\n.meas tran second find v(out) at=1\n\
         .meas tran third avg v(out)\n.end\n",
    );
    fs::write(&output, "PREVIOUS CONTENT\n").unwrap();
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    let report = stdout(&run);
    assert!(report.is_empty(), "{report}");
    assert!(
        !report.contains("first") && !report.contains("third"),
        "a valid card must not be published when another fails: {report}"
    );
    assert!(
        stderr(&run).contains("outside the time range"),
        "{}",
        stderr(&run)
    );
    assert_eq!(
        fs::read_to_string(&output).unwrap(),
        "PREVIOUS CONTENT\n",
        "the destination survives"
    );
    assert_eq!(entries(&dir), ["deck.cir", "keep.raw"]);
    fs::remove_dir_all(&dir).unwrap();
}

/// A 1 kHz square wave (0 -> 1 V, 50 % duty) through a 1 kohm / 1 uF lowpass.
///
/// `v(in)` is the square wave itself: DC 0.5 and single-sided harmonic
/// amplitudes `2/(k*pi)` for odd `k` (0.63662 at the fundamental, 0.21221 at the
/// third), so every value in its Fourier block has an analytic counterpart.
/// `v(out)` is the filtered trace, scaled by `|H(f)| =
/// 1/sqrt(1 + (2*pi*f*R*C)^2)`, which is 0.157179 at 1 kHz and 0.052952 at
/// 3 kHz. PULSE is the periodic source this front end supports; a `sin(...)`
/// source is not part of the port's subset.
const FOUR_DECK: &str = "rc lowpass\nv1 in 0 pulse(0 1 0 1n 1n 0.5m 1m)\n\
     r1 in out 1k\nc1 out 0 1u\n.tran 1u 5m\n.four 1k v(in)\n.four 1k v(out)\n.end\n";

/// The scalar `key` of one Fourier block of a `simulate` report.
fn four_scalar(report: &str, block: &str, key: &str) -> f64 {
    let start = report
        .find(block)
        .unwrap_or_else(|| panic!("no '{block}' in:\n{report}"));
    for line in report[start..].lines() {
        let Some(rest) = line.trim().strip_prefix(key) else {
            continue;
        };
        let Some((_, value)) = rest.split_once('=') else {
            continue;
        };
        return value
            .split_whitespace()
            .next()
            .expect("a value")
            .parse()
            .expect("a number");
    }
    panic!("no '{key}' in '{block}':\n{report}");
}

/// The `(magnitude, phase)` of one harmonic row of a Fourier block.
fn four_harmonic(report: &str, block: &str, order: u32) -> (f64, f64) {
    let start = report
        .find(block)
        .unwrap_or_else(|| panic!("no '{block}' in:\n{report}"));
    for line in report[start..].lines() {
        let mut fields = line.split_whitespace();
        let Some(parsed) = fields.next().and_then(|first| first.parse::<u32>().ok()) else {
            continue;
        };
        if parsed != order {
            continue;
        }
        let _frequency: f64 = fields.next().expect("frequency").parse().expect("a number");
        let magnitude: f64 = fields.next().expect("magnitude").parse().expect("a number");
        let phase: f64 = fields.next().expect("phase").parse().expect("a number");
        return (magnitude, phase);
    }
    panic!("no harmonic {order} in '{block}':\n{report}");
}

/// The `.four` cards of a deck, transformed over the final complete period.
///
/// The Fourier block is appended after the report (and after the `.print` table
/// and `.measure` block), and a transform never changes the written rawfile:
/// this test compares the rawfiles of the same deck with and without `.four`.
#[test]
fn a_four_card_transforms_the_final_period_and_leaves_the_rawfile_alone() {
    let dir = scratch("four-tran");
    let deck = write_deck(&dir, FOUR_DECK);
    let output = dir.join("with.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let report = stdout(&run);
    assert!(
        report.contains("four: 2 analysis(es) of the final complete period"),
        "{report}"
    );
    assert!(report.contains("Fourier analysis for v(in):"), "{report}");
    assert!(report.contains("Fourier analysis for v(out):"), "{report}");

    // The source is the analytic square wave: DC 0.5, fundamental 2/pi and
    // third harmonic 2/(3*pi). On N=200 subintervals the ideal sampled square
    // wave's relative amplitude bias is x/sin(x)-1, x=pi*k/N (below 0.34 %
    // through k=9); the 1 ns ramps are negligible on a 1 ms period.
    let dc = four_scalar(&report, "Fourier analysis for v(in):", "dc");
    assert!((dc - 0.5).abs() < 1e-3, "dc = {dc}");
    let (fundamental, source_phase) = four_harmonic(&report, "Fourier analysis for v(in):", 1);
    assert!(
        (fundamental - 2.0 / std::f64::consts::PI).abs() < 0.01,
        "2/pi = {}, got {fundamental}",
        2.0 / std::f64::consts::PI
    );
    let (third, _) = four_harmonic(&report, "Fourier analysis for v(in):", 3);
    assert!(
        (third - 2.0 / (3.0 * std::f64::consts::PI)).abs() < 0.005,
        "2/(3*pi) = {}, got {third}",
        2.0 / (3.0 * std::f64::consts::PI)
    );

    for order in [7, 9] {
        let (magnitude, _) = four_harmonic(&report, "Fourier analysis for v(in):", order);
        let expected = 2.0 / (f64::from(order) * std::f64::consts::PI);
        assert!((magnitude - expected).abs() < oracle_math::product_add(0.005, expected, 1e-6));
    }

    // Compare the transfer-function phase, not an absolute output phase:
    // subtract the source's phase to cancel the discrete square wave's phase
    // bias and the common window reference. The lowpass delay is -atan(w*RC).
    let gain = |frequency: f64| {
        (1.0 + oracle_math::square(2.0 * std::f64::consts::PI * frequency * 1e-3)).sqrt()
    };
    let (filtered, phase) = four_harmonic(&report, "Fourier analysis for v(out):", 1);
    let expected = 2.0 / std::f64::consts::PI / gain(1e3);
    assert!(
        (filtered - expected).abs() < 0.003,
        "filtered fundamental = {expected}, got {filtered}"
    );
    let expected_phase = -(2.0 * std::f64::consts::PI * 1e3 * 1e-3).atan();
    assert!(
        (phase - source_phase - expected_phase).abs() < 0.02,
        "transfer phase = {expected_phase}, got {}",
        phase - source_phase
    );
    let (filtered_third, _) = four_harmonic(&report, "Fourier analysis for v(out):", 3);
    let expected_third = 2.0 / (3.0 * std::f64::consts::PI) / gain(3e3);
    assert!(
        (filtered_third - expected_third).abs() < 0.002,
        "filtered third = {expected_third}, got {filtered_third}"
    );

    let without = dir.join("without.cir");
    fs::write(
        &without,
        "rc lowpass\nv1 in 0 pulse(0 1 0 1n 1n 0.5m 1m)\nr1 in out 1k\nc1 out 0 1u\n\
         .tran 1u 5m\n.end\n",
    )
    .unwrap();
    let plain = dir.join("without.raw");
    let run = simulate(&plain, &without);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let plain_report = stdout(&run);
    assert!(
        !plain_report.contains("four:"),
        "a deck without .four keeps today's report: {plain_report}"
    );
    assert_eq!(
        without_date(&fs::read_to_string(&output).unwrap()),
        without_date(&fs::read_to_string(&plain).unwrap()),
        "a .four card must not change the written rawfile"
    );
    assert_eq!(
        entries(&dir),
        ["deck.cir", "with.raw", "without.cir", "without.raw"]
    );
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_transformed_vector_the_output_selection_dropped_is_still_transformed() {
    let dir = scratch("four-hidden");
    let deck = write_deck(
        &dir,
        "rc lowpass, transformed but not written\n\
         v1 in 0 pulse(0 1 0 1n 1n 0.5m 1m)\nr1 in out 1k\nc1 out 0 1u\n.tran 1u 5m\n\
         .save v(in)\n.four 1k v(out)\n.end\n",
    );
    let output = dir.join("tran.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let report = stdout(&run);
    assert!(report.contains("variables: time v(in)"), "{report}");
    assert!(report.contains("Fourier analysis for v(out):"), "{report}");
    let written = RawFile::load(&output).expect("parses");
    let plot = written.single_plot().unwrap();
    assert_eq!(plot.value("v(out)", 0), None, "v(out) was not written");
    // The hidden vector is still transformed by the lowpass, not merely listed.
    let (filtered, _) = four_harmonic(&report, "Fourier analysis for v(out):", 1);
    let gain = (1.0 + oracle_math::square(2.0 * std::f64::consts::PI * 1e3 * 1e-3)).sqrt();
    let expected = 2.0 / std::f64::consts::PI / gain;
    assert!(
        (filtered - expected).abs() < 0.003,
        "filtered fundamental = {expected}, got {filtered}"
    );
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_failed_or_unsupported_four_card_publishes_nothing() {
    let dir = scratch("four-fail");
    // The destination must survive, exactly as it does for a bad `.save`.
    let output = dir.join("keep.raw");
    for (card, status, message) in [
        // A period longer than the run.
        (".four 100 v(out)", 2, "the run spans"),
        (".four 1k v(nosuch)", 2, "v(nosuch)"),
        (".four 1k v(out) HARMONICS=101", 2, "bounded Fourier budget"),
        (".four 0 v(out)", 2, "greater than zero"),
        (".four 1k vm(out)", 2, "is an AC component"),
        (".four 1k v(out) bogus=1", 2, "no such .four parameter"),
        (".four 1k all", 2, "cannot be transformed"),
        (".four 1k v(out) NFREQS=4", 3, "the nfreqs= .four parameter"),
    ] {
        let deck = write_deck(
            &dir,
            &format!(
                "rc lowpass\nv1 in 0 pulse(0 1 0 1n 1n 0.5m 1m)\nr1 in out 1k\nc1 out 0 1u\n\
                 .tran 1u 5m\n{card}\n.end\n"
            ),
        );
        fs::write(&output, "PREVIOUS CONTENT\n").unwrap();
        let run = simulate(&output, &deck);
        assert_eq!(run.status.code(), Some(status), "{card}: {}", stderr(&run));
        assert!(run.stdout.is_empty(), "{card}: {}", stdout(&run));
        assert!(stderr(&run).contains(message), "{card}: {}", stderr(&run));
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            "PREVIOUS CONTENT\n",
            "{card}: the destination survives"
        );
    }
    assert_eq!(entries(&dir), ["deck.cir", "keep.raw"]);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_four_card_in_a_run_that_is_not_transient_is_refused_at_evaluation() {
    let dir = scratch("four-ac");
    let deck = write_deck(
        &dir,
        "rc lowpass\nv1 in 0 ac 1\nr1 in out 1k\nc1 out 0 1u\n.ac dec 10 10 10k\n\
         .four 1k v(out)\n.end\n",
    );
    let output = dir.join("keep.raw");
    fs::write(&output, "PREVIOUS CONTENT\n").unwrap();
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
    assert!(stdout(&run).is_empty(), "{}", stdout(&run));
    assert!(
        stderr(&run).contains("transforms a .tran result"),
        "{}",
        stderr(&run)
    );
    assert_eq!(fs::read_to_string(&output).unwrap(), "PREVIOUS CONTENT\n");
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn m6_features_combine_in_one_multi_analysis_deck() {
    // Integration of the M6 slices: `.func` and quoted/braced values feeding
    // E/G/H gains, a SIN source, DC-only options (`itl1`/`itl2`/`srcsteps`/
    // `gminsteps`) that also bound the companion `.tran` initial bias, and two
    // analyses in one rawfile. ngspice-47 batch mode gives the same `op1 tran1`
    // plots, v(o) = v(p) = 6, v(q) = 3, v(s) = -1, i(e1) = -6e-3 and
    // i(h1) = 1e-3 for this deck.
    let dir = scratch("m6-combined");
    let deck = write_deck(
        &dir,
        "m6 combined\n.func g(x) {x*2}\n.param k=3\n\
         v1 a 0 dc 1 sin(0 1 1k)\nr0 a 0 1k\n\
         e1 o 0 a 0 {g(k)}\ne2 p 0 a 0 'k*2'\ng1 0 q a 0 '1m*k'\nrq q 0 1k\n\
         h1 s 0 v1 {g(500)}\nrs s 0 1k\nrp p 0 1k\nro o 0 1k\n\
         .options itl1=60 itl2=70 srcsteps=3 gminsteps=5\n\
         .tran 20u 1m\n.op\n.end\n",
    );
    let output = dir.join("combined.raw");
    let run = simulate(&output, &deck);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    assert!(
        stdout(&run).contains("plots:     op1 tran1 (ngspice batch order)"),
        "{}",
        stdout(&run)
    );
    let written = RawFile::load(&output).expect("parses");
    assert_eq!(
        plotnames(&written),
        ["Operating Point", "Transient Analysis"]
    );
    let op = &written.plots[0].plot;
    for (name, expected) in [
        ("v(o)", 6.0),
        ("v(p)", 6.0),
        ("v(q)", 3.0),
        ("v(s)", -1.0),
        ("i(e1)", -6e-3),
        ("i(h1)", 1e-3),
    ] {
        let value = op.value(name, 0).expect(name).re;
        assert!(
            (value - expected).abs() <= 1e-12 * expected.abs(),
            "{name}: {value} versus C {expected}"
        );
    }
    let tran = &written.plots[1].plot;
    let last = tran.point_count() - 1;
    assert_eq!(tran.value("time", last).unwrap().re, 1e-3);
    assert!(tran.value("v(o)", last).unwrap().re.abs() < 1e-9);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_m6_gate_deck_runs_every_analysis_end_to_end() {
    // The M6 exit gate: a SIN-driven 1:2 K transformer into a non-inverting
    // G/E op-amp stage (gain {gain} = 10 from `.param`, rf = {(gain-1)*rg}),
    // a `.func` B limiter v(lim) = 2 tanh(v(out)/2) and an H sense
    // v(isense) = 100 i(vsense) = v(lim)/10. `golden verify` compares every
    // plot with C; this checks the circuit relations the port must honour.
    let dir = scratch("m6_gate");
    let output = dir.join("gate.raw");
    let run = simulate(&output, &fixture("m6_gate"));
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    assert!(
        stdout(&run).contains("plots:     ac1 dc1 op1 tran1 (ngspice batch order)"),
        "{}",
        stdout(&run)
    );
    let written = RawFile::load(&output).expect("parses");
    let committed = golden("m6_gate");
    assert_eq!(plotnames(&written), plotnames(&committed));
    // The same vectors as C (golden verify matches them by name; C's column
    // order differs for this deck).
    for (got, want) in written.plots.iter().zip(&committed.plots) {
        let mut want_names = variable_names(&want.plot);
        let mut got_names = variable_names(&got.plot);
        got_names.sort_unstable();
        want_names.sort_unstable();
        assert_eq!(got_names, want_names, "{}", got.plot.plotname);
    }
    let column = |plot: usize, name: &str| {
        written.plots[plot]
            .plot
            .column(name)
            .unwrap_or_else(|| panic!("plot {plot}: no {name}"))
    };
    let close = |what: &str, got: f64, want: f64, relative: f64| {
        assert!(
            (got - want).abs() <= oracle_math::product_add(relative, want.abs(), 1e-9),
            "{what}: {got} != {want}"
        );
    };
    // AC at 10 Hz: the closed-loop gain is 10 (the loop gain is about 1e4
    // there), and the limiter's small-signal slope at the 0 V bias is 1.
    let (s1, out, lim, isense) = (
        column(0, "v(s1)")[0],
        column(0, "v(out)")[0],
        column(0, "v(lim)")[0],
        column(0, "v(isense)")[0],
    );
    close("ac gain", (out / s1).magnitude(), 10., 1e-3);
    close("ac limiter", (lim - out).magnitude(), 0., 1e-9);
    close(
        "ac sense",
        (isense * ngspice_rs::primitives::Complex::real(10.) - lim).magnitude(),
        0.,
        1e-9,
    );
    // DC: the secondary shorts v(s1) to ground, so v(out) = -9 vref, and the
    // limiter and sense follow it exactly at every point.
    let sweep = column(1, "v(v-sweep)");
    let (out, lim, isense) = (
        column(1, "v(out)"),
        column(1, "v(lim)"),
        column(1, "v(isense)"),
    );
    for point in 0..sweep.len() {
        let vref = sweep[point].re;
        close("dc out", out[point].re, -9. * vref, 1e-3);
        close(
            "dc limiter",
            lim[point].re,
            2. * (out[point].re / 2.).tanh(),
            1e-9,
        );
        close("dc sense", isense[point].re, lim[point].re / 10., 1e-9);
    }
    // The operating point is at rest: every source is 0 V at DC.
    for value in written.plots[2].plot.row(0).unwrap() {
        assert!(value.magnitude() < 1e-9, "{value}");
    }
    // Transient: the 0.1 V, 1 kHz drive reaches about 2 V at v(out), where
    // the limiter visibly compresses; it stays algebraic at every point.
    let (out, lim, isense) = (
        column(3, "v(out)"),
        column(3, "v(lim)"),
        column(3, "v(isense)"),
    );
    let peak = out.iter().map(|value| value.re.abs()).fold(0., f64::max);
    assert!((1.5..2.5).contains(&peak), "peak {peak}");
    // The B source is linearized at the previous Newton iterate and NIiter
    // returns the iterate its last load used (CKTrhsOld), so the limiter
    // holds to the deck's reltol (1e-4), not exactly: C ngspice (SPARSE)
    // misses 2 tanh(v(out)/2) by up to 1.0e-4 relative (1.5e-4 V) on this
    // deck, the port by the same at the same time points.
    for point in 0..out.len() {
        close(
            "tran limiter",
            lim[point].re,
            2. * (out[point].re / 2.).tanh(),
            2e-4,
        );
        close("tran sense", isense[point].re, lim[point].re / 10., 1e-6);
    }
    let lim_peak = lim.iter().map(|value| value.re.abs()).fold(0., f64::max);
    assert!(lim_peak < 0.9 * peak, "limiter {lim_peak} vs {peak}");
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn equal_braced_noise_bounds_schedule_one_plot_and_preserve_later_names() {
    let dir = scratch("noise-braced");
    let deck = write_deck(
        &dir,
        "noise expressions\n.param f0=1k\nv1 in 0 ac 1\nr1 in out 1k\nr2 out 0 1k\n.noise v(out) v1 dec 2 {f0} {2*f0/2}\n.noise v(out) v1 dec 2 1k 10k\n.end\n",
    );
    let output = dir.join("out.raw");
    let run = simulate(&output, &deck);
    assert!(run.status.success(), "{}", stderr(&run));
    let raw = RawFile::load(&output).unwrap();
    assert_eq!(raw.plots.len(), 3);
    assert_eq!(raw.plots[2].plot.point_count(), 1);
    for name in ["noise1", "noise2", "noise3"] {
        assert!(stdout(&run).contains(name), "{}", stdout(&run));
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn binary_cli_output_and_encoding_precedence() {
    use ngspice_rs::analysis::RawFormat;
    let dir = scratch("binary-format");
    let deck = write_deck(
        &dir,
        "binary test\nV1 in 0 1 ac 1\nR1 in 0 1k\n.op\n.ac lin 2 1 2\n.control\nset filetype=ascii\n.endc\n.end\n",
    );
    let raw = dir.join("out.raw");
    let run = Command::new(
        std::env::var_os("CARGO_BIN_EXE_spice-rs").expect("Cargo supplies the test executable"),
    )
    .args(["simulate", "--format", "binary", "--output"])
    .arg(&raw)
    .arg(&deck)
    .output()
    .unwrap();
    assert!(run.status.success(), "{}", stderr(&run));
    assert_eq!(
        RawFormat::detect(&fs::read(&raw).unwrap()).unwrap(),
        RawFormat::Binary
    );
    assert_eq!(RawFile::load(&raw).unwrap().plots.len(), 2);
    assert!(stdout(&run).contains("ngspice binary rawfile with 2 plots"));
    let run = Command::new(
        std::env::var_os("CARGO_BIN_EXE_spice-rs").expect("Cargo supplies the test executable"),
    )
    .args(["simulate", "--output"])
    .arg(&raw)
    .arg(&deck)
    .env("SPICE_ASCIIRAWFILE", "0")
    .output()
    .unwrap();
    assert!(run.status.success(), "{}", stderr(&run));
    assert_eq!(
        RawFormat::detect(&fs::read(&raw).unwrap()).unwrap(),
        RawFormat::Ascii
    );
    fs::write(&deck, "binary test\nV1 in 0 1\nR1 in 0 1k\n.op\n.end\n").unwrap();
    for (environment, expected) in [("0", RawFormat::Binary), ("1", RawFormat::Ascii)] {
        let run = Command::new(
            std::env::var_os("CARGO_BIN_EXE_spice-rs").expect("Cargo supplies the test executable"),
        )
        .args(["simulate", "--output"])
        .arg(&raw)
        .arg(&deck)
        .env("SPICE_ASCIIRAWFILE", environment)
        .output()
        .unwrap();
        assert!(run.status.success(), "{}", stderr(&run));
        assert_eq!(
            RawFormat::detect(&fs::read(&raw).unwrap()).unwrap(),
            expected
        );
    }
}

#[test]
fn ascii_plot_is_routed_and_failures_publish_nothing() {
    let dir = scratch("asciiplot");
    let deck = write_deck(
        &dir,
        "plot test\nV1 in 0 0\nR1 in 0 1k\n.dc v1 0 1 .25\n.plot dc v(in)\n.end\n",
    );
    let raw = dir.join("out.raw");
    let run = simulate(&raw, &deck);
    assert!(run.status.success(), "{}", stderr(&run));
    assert!(stdout(&run).contains("Legend:  + = v(in)"));
    assert!(stdout(&run).contains("plot: DC transfer characteristic"));
    let before = fs::read(&raw).unwrap();
    fs::write(
        &deck,
        "bad plot\nV1 in 0 1\nR1 in 0 1k\n.op\n.plot dc v(in)\n.end\n",
    )
    .unwrap();
    let run = simulate(&raw, &deck);
    assert!(!run.status.success());
    assert_eq!(run.stdout, [] as [u8; 0]);
    assert_eq!(fs::read(&raw).unwrap(), before);
}

#[test]
fn extended_measurements_use_full_data_and_physical_axis() {
    let dir = scratch("extended-measure");
    let deck = write_deck(
        &dir,
        "measurement test\nV1 in 0 0\nR1 in 0 1k\n.dc v1 0 2 .25\n.save i(v1)\n.meas dc crossing WHEN v(in)=.5 rise=1 td=.1\n.meas dc found FIND v(in) WHEN v(in)=.75\n.meas dc slope DERIV v(in) AT=1\n.meas dc slopewhen DERIV v(in) WHEN v(in)=1.25\n.meas dc low MIN_AT v(in)\n.meas dc high MAX_AT v(in)\n.meas dc range PP v(in)\n.meas dc area INTEG v(in)\n.meas dc rms RMS v(in)\n.end\n",
    );
    let run = simulate(&dir.join("out.raw"), &deck);
    assert!(run.status.success(), "{}", stderr(&run));
    let text = stdout(&run);
    for (name, expected) in [
        ("crossing", 0.5),
        ("found", 0.75),
        ("slope", 1.),
        ("slopewhen", 1.),
        ("low", 0.),
        ("high", 2.),
        ("range", 2.),
        ("area", 2.),
        ("rms", (4_f64 / 3.).sqrt()),
    ] {
        let line = text
            .lines()
            .find(|line| line.starts_with(name) && line.contains('='))
            .unwrap();
        let value: f64 = line
            .split('=')
            .nth(1)
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!((value - expected).abs() < 1e-12, "{name}: {line}");
    }
}

#[test]
#[ignore = "requires NGSPICE_BIN; C loads Rust binary real and complex plots"]
fn c_reads_the_cli_binary_rawfile() {
    let binary = std::env::var("NGSPICE_BIN").expect("NGSPICE_BIN");
    assert!(Path::new(&binary).is_absolute());
    let scratch = ngspice_conformance::ngspice::Scratch::new("c-binary-read").unwrap();
    let dir = scratch.path();
    let deck = write_deck(
        dir,
        "binary C test\nV1 in 0 1 ac 1\nR1 in 0 1k\n.op\n.ac lin 2 1 2\n.end\n",
    );
    let raw = dir.join("out.raw");
    let run = Command::new(
        std::env::var_os("CARGO_BIN_EXE_spice-rs").expect("Cargo supplies the test executable"),
    )
    .args(["simulate", "--format", "binary", "--output"])
    .arg(&raw)
    .arg(&deck)
    .output()
    .unwrap();
    assert!(run.status.success(), "{}", stderr(&run));
    let control = dir.join("read.cir");
    fs::write(&control, format!("Read Rust binary\n.control\nload {}\nsetplot op1\nprint v(in)\nsetplot ac1\nprint v(in)\nquit\n.endc\n.end\n", raw.display())).unwrap();
    let run = ngspice_conformance::process::run(
        binary,
        dir,
        &[std::ffi::OsStr::new("-b"), control.as_os_str()],
        ngspice_conformance::process::ProcessLimits::ORACLE,
    )
    .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    assert!(
        !String::from_utf8_lossy(&run.stderr)
            .to_lowercase()
            .contains("error"),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    assert!(
        String::from_utf8_lossy(&run.stdout).contains("1.000000e+00"),
        "{}",
        String::from_utf8_lossy(&run.stdout)
    );
}

#[test]
#[ignore = "requires NGSPICE_BIN; compare ASCII plot legend and physical rows"]
fn ascii_plot_data_match_c_text_output() {
    let binary = std::env::var("NGSPICE_BIN").expect("NGSPICE_BIN");
    let scratch = ngspice_conformance::ngspice::Scratch::new("c-asciiplot").unwrap();
    let dir = scratch.path();
    let deck = write_deck(
        dir,
        "plot test\nV1 in 0 0\nR1 in 0 1k\n.dc v1 0 1 .25\n.plot dc v(in)\n.end\n",
    );
    let ours = simulate(&dir.join("out.raw"), &deck);
    let theirs = ngspice_conformance::process::run(
        binary,
        dir,
        &[std::ffi::OsStr::new("-b"), deck.as_os_str()],
        ngspice_conformance::process::ProcessLimits::ORACLE,
    )
    .unwrap();
    assert!(ours.status.success(), "{}", stderr(&ours));
    assert!(
        theirs.status.success(),
        "{}",
        String::from_utf8_lossy(&theirs.stderr)
    );
    let rows = |text: String| -> Vec<(f64, f64)> {
        text.lines()
            .filter_map(|line| {
                let mut words = line.split_whitespace();
                let axis = words.next()?.parse::<f64>().ok()?;
                let value = words.next()?.parse::<f64>().ok()?;
                let drawing = words.collect::<String>();
                drawing.contains('+').then_some((axis, value))
            })
            .collect()
    };
    assert!(
        String::from_utf8_lossy(&theirs.stdout)
            .into_owned()
            .contains("Legend:")
    );
    assert!(
        String::from_utf8_lossy(&theirs.stdout)
            .into_owned()
            .contains("+ = v(in)")
    );
    assert_eq!(
        rows(stdout(&ours)),
        rows(String::from_utf8_lossy(&theirs.stdout).into_owned())
    );
    assert_eq!(rows(stdout(&ours)).len(), 5);
}

#[test]
fn fourier_frontend_settings_reach_the_cli() {
    let dir = scratch("fourier-settings");
    let deck = write_deck(
        &dir,
        "settings\nV1 out 0 sin(0 1 1k)\nR1 out 0 1k\n.tran 1u 4m\n.four 1k v(out)\n.control\nset nfreqs=5 nperiods=2 polydegree=3 fourgridsize=256\n.endc\n.end\n",
    );
    let run = simulate(&dir.join("out.raw"), &deck);
    assert!(run.status.success(), "{}", stderr(&run));
    assert!(
        stdout(&run).contains("512 subinterval(s)"),
        "{}",
        stdout(&run)
    );
    let parsed = ngspice_rs::netlist::Parser::new()
        .parse_file(&deck)
        .unwrap();
    let config = ngspice_rs::analysis::RunConfig::from_netlist(&parsed).unwrap();
    assert_eq!(config.fourier_settings().unwrap().polydegree, 3);
    let written = ngspice_rs::netlist::write_netlist(&parsed).unwrap();
    assert!(written.contains("set nfreqs=5 nperiods=2 polydegree=3 fourgridsize=256"));
}

const STREAMED_RC: &str =
    "streamed rc\nv1 in 0 pulse(0 1 1m 1u 1u 1m 2m)\nr1 in out 1k\nc1 out 0 1u\n";

/// Runs `deck` with `--format <format>` into `dir/<name>` and returns the
/// rawfile's bytes without its `Date:` line.
fn rawfile_without_date(dir: &Path, name: &str, deck: &Path, format: &str) -> Vec<u8> {
    let output = dir.join(name);
    let run = cli(&[
        "simulate",
        "--format",
        format,
        "--output",
        output.to_str().unwrap(),
        deck.to_str().unwrap(),
    ]);
    assert_eq!(run.status.code(), Some(0), "{}", stderr(&run));
    let bytes = fs::read(&output).unwrap();
    let date = bytes
        .windows(6)
        .position(|window| window == b"Date: ")
        .expect("a Date: header");
    let end = date
        + bytes[date..]
            .iter()
            .position(|byte| *byte == b'\n')
            .unwrap()
        + 1;
    let stamp = &bytes[date..end];
    let mut normalized = Vec::with_capacity(bytes.len());
    let mut rest = bytes.as_slice();
    while let Some(index) = rest.windows(stamp.len()).position(|window| window == stamp) {
        normalized.extend_from_slice(&rest[..index]);
        rest = &rest[index + stamp.len()..];
    }
    normalized.extend_from_slice(rest);
    normalized
}

#[test]
fn a_streamed_transient_writes_exactly_what_a_stored_one_writes() {
    // Without a .measure/.four/.print the .tran plot streams into the rawfile
    // (M10 0.5g); a .measure card makes the run keep the full plot. Neither
    // changes the rawfile, with or without a .save selection.
    let dir = scratch("streamed-tran");
    for save in ["", ".save v(out)\n"] {
        let streamed = write_deck(&dir, &format!("{STREAMED_RC}.tran 0.1m 6m\n{save}.end\n"));
        let streamed_path = dir.join("streamed.cir");
        fs::rename(&streamed, &streamed_path).unwrap();
        let stored = write_deck(
            &dir,
            &format!("{STREAMED_RC}.tran 0.1m 6m\n{save}.measure tran top max v(out)\n.end\n"),
        );
        for format in ["ascii", "binary"] {
            let want = rawfile_without_date(&dir, "stored.raw", &stored, format);
            let got = rawfile_without_date(&dir, "streamed.raw", &streamed_path, format);
            assert_eq!(got, want, "{format} {save:?}");
        }
        let written = RawFile::load(dir.join("streamed.raw")).unwrap();
        let plot = written.single_plot().unwrap();
        assert!(plot.point_count() > 60, "every accepted point is written");
        if save.is_empty() {
            assert_eq!(variable_names(plot), ["time", "v(in)", "v(out)", "i(v1)"]);
        } else {
            assert_eq!(variable_names(plot), ["time", "v(out)"]);
        }
    }
    assert_eq!(
        entries(&dir),
        ["deck.cir", "stored.raw", "streamed.cir", "streamed.raw"]
    );
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_streamed_transient_that_fails_publishes_nothing_and_leaves_no_spool() {
    let dir = scratch("streamed-failure");
    let output = dir.join("keep.raw");
    for (tail, message) in [
        // Fails at the header, before the initial operating point.
        (".tran 0.1m 6m\n.save v(nosuch)\n", "v(nosuch)"),
        // Fails mid-run, after points were already spooled.
        (".tran 0.1m 6m maxsteps=20\n", "work limit of 20"),
    ] {
        fs::write(&output, "PREVIOUS CONTENT\n").unwrap();
        let deck = write_deck(&dir, &format!("{STREAMED_RC}.op\n{tail}.end\n"));
        let run = simulate(&output, &deck);
        assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
        assert!(stderr(&run).contains(message), "{}", stderr(&run));
        assert!(run.stdout.is_empty(), "{}", stdout(&run));
        assert_eq!(fs::read_to_string(&output).unwrap(), "PREVIOUS CONTENT\n");
        assert_eq!(entries(&dir), ["deck.cir", "keep.raw"], "{tail}");
    }
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn concurrent_simulations_to_one_destination_publish_complete_runs() {
    let dir = scratch("concurrent-publish");
    let output = dir.join("same.raw");
    let first = dir.join("first.cir");
    let second = dir.join("second.cir");
    fs::write(
        &first,
        "first\nv1 in 0 dc 1\nr1 in out 1k\nc1 out 0 1u\n.op\n.tran 0.1m 1m\n.end\n",
    )
    .unwrap();
    fs::write(
        &second,
        "second\nv1 in 0 dc 2\nr1 in out 1k\nc1 out 0 1u\n.op\n.tran 0.1m 1m\n.end\n",
    )
    .unwrap();
    fs::write(&output, "PREVIOUS").unwrap();
    let barrier = std::sync::Barrier::new(6);
    std::thread::scope(|scope| {
        let mut runs = Vec::new();
        for i in 0..6 {
            let deck = if i % 2 == 0 { &first } else { &second };
            let output = &output;
            let barrier = &barrier;
            runs.push(scope.spawn(move || {
                barrier.wait();
                simulate(output, deck)
            }));
        }
        for run in runs {
            let run = run.join().unwrap();
            assert!(run.status.success(), "{}", stderr(&run));
        }
    });
    let written = RawFile::load(&output).unwrap();
    assert_eq!(written.len(), 2);
    let title = &written.plots[0].title;
    let voltage = match title.as_str() {
        "first" => 1.,
        "second" => 2.,
        other => panic!("unexpected title {other}"),
    };
    for raw in &written.plots {
        assert_eq!(&raw.title, title);
        assert!(raw.plot.point_count() > 0);
        for value in raw.plot.column("v(in)").unwrap() {
            assert!((value.re - voltage).abs() < 1e-12);
        }
    }
    assert_eq!(entries(&dir), ["first.cir", "same.raw", "second.cir"]);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn mixed_batch_streaming_and_retention_are_byte_identical() {
    let dir = scratch("mixed-output-plan");
    let input = "mixed outputs\nv1 in 0 dc 1 ac 1 pulse(0 1 1m 1u 1u 1m 2m)\nr1 in out 1k\nc1 out 0 1u\n.options keepopinfo\n.ac dec 8 1 1k\n.dc v1 0 1 0.1\n.op\n.tran 0.1m 6m\n.tran 0.1m 4m\n.noise v(out) v1 dec 4 1 1k 3\n.noise v(out) v1 lin 1 1k 1k\n";
    for flags in ["", ".control\nset sqrnoise\n.endc\n"] {
        let streamed = dir.join("streamed.cir");
        fs::write(&streamed, format!("{input}{flags}.end\n")).unwrap();
        let retained = write_deck(
            &dir,
            &format!(
                "{input}{flags}.print ac all\n.print dc all\n.print noise all\n.measure tran top max v(out)\n.end\n"
            ),
        );
        for format in ["ascii", "binary"] {
            let actual = rawfile_without_date(&dir, "streamed.raw", &streamed, format);
            let expected = rawfile_without_date(&dir, "retained.raw", &retained, format);
            assert_eq!(actual, expected, "{format} {flags}");
        }
        let raw = RawFile::load(dir.join("streamed.raw")).unwrap();
        assert_eq!(raw.len(), 11);
        assert_eq!(raw.plots[0].plot.plotname, "AC Operating Point");
        assert_eq!(raw.plots[1].plot.plotname, "AC Analysis");
        assert_eq!(raw.plots[9].plot.point_count(), 5);
        assert_eq!(raw.plots[10].plot.point_count(), 1);
    }
    assert_eq!(
        entries(&dir),
        ["deck.cir", "retained.raw", "streamed.cir", "streamed.raw"]
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn projected_ac_and_dc_streaming_matches_retained_outputs() {
    let dir = scratch("projected-sweeps");
    let input = "projected outputs\nv1 in 0 dc 1 ac 1\nr1 in out 1k\nr2 out 0 1k\n.ac dec 10 1 1k\n.dc v1 0 5 0.1\n.save v(out)\n";
    let streamed = dir.join("streamed.cir");
    fs::write(&streamed, format!("{input}.end\n")).unwrap();
    let retained = write_deck(
        &dir,
        &format!("{input}.print ac v(out)\n.measure dc hidden max v(in)\n.end\n"),
    );
    for format in ["ascii", "binary"] {
        assert_eq!(
            rawfile_without_date(&dir, "streamed.raw", &streamed, format),
            rawfile_without_date(&dir, "retained.raw", &retained, format),
        );
    }
    let raw = RawFile::load(dir.join("streamed.raw")).unwrap();
    assert_eq!(variable_names(&raw.plots[0].plot), ["frequency", "v(out)"]);
    assert_eq!(raw.plots[1].plot.variable_count(), 2);
    let run = simulate(&dir.join("retained.raw"), &retained);
    assert!(stdout(&run).contains("hidden"), "{}", stdout(&run));
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn cli_transient_work_budget_preserves_destination_on_preflight_and_runtime_exhaustion() {
    let dir = scratch("work-budget");
    let deck = write_deck(
        &dir,
        "work budget\nv1 in 0 1\nr1 in out 1k\nr2 out 0 1k\n.op\n.tran 1n 100n 0 1n\n.end\n",
    );
    let output = dir.join("keep.raw");
    fs::write(&output, b"previous output").unwrap();
    for budget in ["20", "101"] {
        let run = cli(&[
            "simulate",
            "--format",
            "ascii",
            "--transient-work-budget",
            budget,
            "--output",
            output.to_str().unwrap(),
            deck.to_str().unwrap(),
        ]);
        assert_eq!(run.status.code(), Some(2), "{}", stderr(&run));
        assert!(
            stderr(&run).contains(&format!("work limit of {budget}")),
            "{}",
            stderr(&run)
        );
        assert_eq!(fs::read(&output).unwrap(), b"previous output");
        assert_eq!(entries(&dir), ["deck.cir", "keep.raw"]);
    }
    for budget in ["0", "-1", "1.5", "18446744073709551616"] {
        let run = cli(&[
            "simulate",
            "--transient-work-budget",
            budget,
            "--output",
            output.to_str().unwrap(),
            deck.to_str().unwrap(),
        ]);
        assert_eq!(run.status.code(), Some(1), "{}", stderr(&run));
    }
    let run = cli(&[
        "simulate",
        "--transient-work-budget=30000000",
        "--format",
        "ascii",
        "--output",
        output.to_str().unwrap(),
        deck.to_str().unwrap(),
    ]);
    assert!(run.status.success(), "{}", stderr(&run));
    fs::remove_dir_all(&dir).unwrap();
}

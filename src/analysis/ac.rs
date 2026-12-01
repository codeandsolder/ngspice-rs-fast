//! Linear complex small-signal analysis on the SPARSE 1.3 complex LU.
//!
//! The frequency grid ([`frequency_grid`]) and the linearized system
//! ([`SmallSignal`]) are shared with the `.sp` driver
//! (`crate::analysis::sparam`), because `span.c` steps frequencies and
//! prepares its operating point exactly as `acan.c` does.
use crate::analysis::frequency::{Advance, FrequencyPlan};
use crate::analysis::linear::{number, plot, unsupported};
use crate::analysis::results::SelectedOutput;
use crate::analysis::{AnalysisPlan, Plot, PointSink};
use crate::devices::linear::LinearSystem;
use crate::devices::{Circuit, passive_network::ReportPhase};
use crate::maths::Vector;
#[cfg(test)]
use crate::maths::complex::ComplexMatrix;
use crate::maths::complex::SpectralAssembly;
use crate::primitives::{Complex, Real, SpiceResult};

pub(super) fn run(
    circuit: &mut Circuit,
    request: &AnalysisPlan,
    context: &crate::analysis::AnalysisContext,
    grid: &FrequencyPlan,
    include_bias: bool,
    sink: &mut dyn PointSink,
) -> SpiceResult<()> {
    let settings = request.dc_settings().clone();
    circuit.finalize()?;
    let mut small_signal = SmallSignal::prepare(circuit, request, context, settings)?;
    for bias in small_signal.retained_bias(circuit, request, context, include_bias)? {
        sink.complete(bias)?;
    }
    let output = plot(
        circuit,
        "ac1",
        "AC Analysis",
        Some(("frequency", "frequency")),
        true,
        ReportPhase::SmallSignal,
    )?;
    let plot = &output.header;
    sink.begin(plot)?;
    let mut selected = SelectedOutput::bind(sink, &output, circuit.unknown_count(), true)?;
    // NIacIter on the circuit's own matrix: the first AC solve of the
    // circuit reorders (`SMPcReorder`, starting from the real pivot order),
    // later frequencies refactor (`SMPcLUfac`) and reorder only after a zero
    // pivot. The analysis retains its numeric assembly and solve storage;
    // an immutable load also retains the already accumulated source RHS.
    let mut point = Vec::with_capacity(plot.variable_count());
    let mut rhs = small_signal.system().ac_rhs();
    let refresh_rhs = small_signal.varies() || small_signal.reassembles();
    let mut x = Vec::new();
    let mut scratch = Vec::new();
    for f in grid.values() {
        small_signal.at_frequency(context, f, |system, assembly| {
            if assembly.order() == 0 {
                return Ok(());
            }
            if refresh_rhs {
                system.ac_rhs_into(&mut rhs);
            }
            assembly
                .factorize(2. * std::f64::consts::PI * f)?
                .solve_into(&rhs, &mut scratch, &mut x, false)
        })?;
        let model = context.model_context().with_frequency(f);
        let observed = if let Some(output) = selected.as_ref() {
            small_signal
                .prepared()
                .observe_parameters_selected(&model, output.observations())?
        } else {
            small_signal.prepared().observe_parameters(&model)?
        };
        if let Some(output) = selected.as_mut() {
            output.complex(sink, Some(f), &x, &observed)?;
        } else {
            point.clear();
            point.push(Complex::real(f));
            point.extend_from_slice(&x);
            output.append_reports(&mut point);
            point.extend(observed);
            plot.check_point(&point)?;
            sink.point(&point)?;
        }
    }
    sink.end()
}

/// Which C frequency loop a grid follows: `acan.c` has a special decade delta
/// that `span.c` lacks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum GridKind {
    /// `.ac` (`ACan`).
    Ac,
    /// `.sp` (`SPan`).
    Sp,
}

/// The `acan.c`/`span.c` frequency grid of `lin|dec|oct points start stop`,
/// the first four positional arguments of the card, generated as C does:
/// iteratively (`freq *= delta` or `freq += delta`) while
/// `freq <= stop + freqTol`, with `freqTol = delta * stop * reltol` (log) or
/// `delta * reltol` (linear).
///
/// C quirks kept on purpose: a linear sweep of fewer than three points uses
/// `delta = 0` and so yields only the start frequency (Richard `McRoberts`'
/// patch tests `ACnumberSteps - 1 > 1`); `.ac dec` spanning a decade or more
/// uses `delta = exp(ln(stop/start) / floor(|log10(stop/start)| * points))`
/// so the last point lands on `stop`.
pub(super) fn frequency_grid(
    arguments: &[String],
    reltol: Real,
    kind: GridKind,
) -> SpiceResult<FrequencyPlan> {
    let argument = |index: usize| arguments.get(index).map(String::as_str);
    let mode = argument(0).unwrap_or_default().to_ascii_lowercase();
    // ACnumberSteps is IF_INTEGER: floor(0.5 + value).
    let points = argument(1)
        .and_then(crate::primitives::parse_spice_number)
        .and_then(crate::primitives::c_integer)
        .filter(|n| *n > 0 && *n <= 100_000)
        .and_then(|n| u32::try_from(n).ok())
        .ok_or_else(|| unsupported("AC points must be in 1..=100000"))?;
    let start = number(argument(2), "start frequency")?;
    let stop = number(argument(3), "stop frequency")?;
    let steps = Real::from(points);
    let logarithmic = mode != "lin";
    if logarithmic && start <= 0. {
        // acan.c/span.c: "ERROR: AC startfreq <= 0", E_PARMVAL.
        return Err(unsupported("AC start frequency must be > 0 for dec/oct"));
    }
    if start < 0. || stop < start {
        return Err(unsupported("invalid AC frequency bounds"));
    }
    let delta = match mode.as_str() {
        "dec" if kind == GridKind::Ac && stop / 10. >= start => {
            let num_steps = ((stop / start).log10().abs() * steps).floor();
            ((stop / start).ln() / num_steps).exp()
        }
        "dec" if stop <= start && kind == GridKind::Ac => 1.,
        "dec" => (10f64.ln() / steps).exp(),
        "oct" => (2f64.ln() / steps).exp(),
        "lin" if points - 1 > 1 => (stop - start) / (steps - 1.),
        "lin" => 0.,
        _ => return Err(unsupported("AC sweep mode must be lin, dec or oct")),
    };
    let tolerance = if logarithmic {
        delta * stop * reltol
    } else {
        delta * reltol
    };
    let advance = if logarithmic {
        match delta {
            1. => Advance::Single,
            _ => Advance::Multiply(delta),
        }
    } else {
        match delta {
            0. => Advance::Single,
            _ => Advance::Add(delta),
        }
    };
    let analysis = match kind {
        GridKind::Ac => ".ac",
        GridKind::Sp => ".sp",
    };
    FrequencyPlan::new(start, stop, tolerance, advance, analysis)
}

/// `CKTacLoad`: the small-signal system at `omega` loaded into the circuit's
/// own matrix, so that factoring it shares SPARSE's frame and pivot order
/// with the real solves (`NIacIter`). Falls back to a standalone matrix when
/// a small-signal stamp lies outside the circuit's allocated elements.
///
/// # Errors
/// Invalid assembly.
#[cfg(test)]
fn ac_matrix(circuit: &Circuit, system: &LinearSystem, omega: Real) -> SpiceResult<ComplexMatrix> {
    if let Some(pattern) = circuit.matrix_pattern()
        && let Some(matrix) = ComplexMatrix::from_operators_grouped_on(
            &pattern,
            &system.a,
            &system.e,
            &system.e_groups,
            omega,
        )?
    {
        return Ok(matrix);
    }
    ComplexMatrix::from_operators_grouped(&system.a, &system.e, &system.e_groups, omega)
}

/// The circuit linearized at its DC operating point, as `acan.c` and `span.c`
/// prepare it before their frequency loops.
pub(super) struct SmallSignal<'a> {
    prepared: crate::devices::PreparedRun<'a>,
    settings: crate::analysis::bias::DcSettings,
    start: crate::analysis::bias::OperatingPointStart,
    workspace: crate::analysis::newton::CircuitNewtonWorkspace,
    state1: crate::devices::StateSnapshot,
    system: LinearSystem,
    spectral: Option<SpectralAssembly>,
    spectral_load: Option<crate::devices::circuit::SpectralLoadPlan>,
    /// A `hertz`-dependent device forces a new operating point per frequency.
    varies: bool,
    /// A device whose small-signal stamp depends on the frequency (a
    /// transmission line) forces a reassembly, not a new operating point,
    /// per frequency.
    reassemble: bool,
    previous: Vector,
}

impl<'a> SmallSignal<'a> {
    /// Solves the operating point and assembles the small-signal system.
    pub(crate) fn prepare(
        circuit: &'a Circuit,
        request: &AnalysisPlan,
        context: &crate::analysis::AnalysisContext,
        settings: crate::analysis::bias::DcSettings,
    ) -> SpiceResult<Self> {
        let prepared = circuit.prepare_run();
        let start = crate::analysis::bias::OperatingPointStart::resolve(circuit, request)?;
        let mut workspace = crate::analysis::newton::CircuitNewtonWorkspace::default();
        let solved = start.solve(
            &prepared,
            &context.model_context(),
            &settings,
            None,
            &mut workspace,
        )?;
        // The MODEINITSMSIG load's state writes outlive the analysis (C keeps
        // one CKTstate0 per deck): later analyses read them back.
        prepared.record_small_signal_state(&context.model_context(), &solved.values)?;
        // acan.c reloads with MODEINITSMSIG after CKTop, and SWload/CSWload then
        // copy CKTstate1 into CKTstate0. CKTop never accepts or rotates states, so
        // CKTstate1 is still the zero ("really off") vector: the AC conductance of
        // a switch is that of the accepted history, not of the converged
        // operating point (`swacload.c`/`cswacld.c`). The operating point's own
        // trial state is therefore used only by devices whose explicitly
        // selected constitutive law requires it (e.g. LTspice switches).
        let state1 = circuit.bias_small_signal_snapshot(&solved.trial)?;
        let system = prepared.small_signal_system_at(
            &context.model_context(),
            &solved.values,
            Some(&state1),
        )?;
        // acan.c: with a `hertz`-dependent device (CKTvarHertz) the operating
        // point is re-solved at every frequency, warm-started from the previous.
        let (varies, reassemble) = prepared.spectral_dependencies(&context.model_context())?;
        let spectral_load = if reassemble && !varies {
            Some(prepared.bind_spectral_load(&context.model_context(), &solved.values, &state1)?)
        } else {
            None
        };
        // A non-varying AC analysis does not need the DC stamp workspace
        // after its initial bias. Retain scratch only for repeated bias solves.
        if varies {
            workspace.recycle_next(solved.next);
        } else {
            workspace = crate::analysis::newton::CircuitNewtonWorkspace::default();
        }
        Ok(Self {
            prepared,
            settings,
            start,
            workspace,
            state1,
            system,
            spectral: None,
            spectral_load,
            varies,
            reassemble,
            previous: solved.values,
        })
    }

    /// Publish the original bias of this analysis, not a second `CKTop`.
    /// Only the multi-plot interface requests the optional retained plot.
    pub(super) fn retained_bias(
        &self,
        circuit: &Circuit,
        request: &AnalysisPlan,
        context: &crate::analysis::AnalysisContext,
        include: bool,
    ) -> SpiceResult<Vec<Plot>> {
        if !include {
            return Ok(Vec::new());
        }
        let title = match request.kind() {
            crate::primitives::AnalysisKind::Noise => "NOISE Operating Point",
            crate::primitives::AnalysisKind::Distortion
            | crate::primitives::AnalysisKind::PoleZero => "Distortion Operating Point",
            _ => "AC Operating Point",
        };
        let output = plot(circuit, "op1", title, None, false, ReportPhase::Steady)?;
        let mut point = Vec::with_capacity(output.header.variables().len());
        point.extend(self.bias().as_slice().iter().copied().map(Complex::real));
        output.append_reports(&mut point);
        // Spectral observations support scalar instance parameters. Include
        // them in the bias row as well; its header already names them.
        point.extend(self.prepared.observe_parameters(&context.model_context())?);
        let mut plot = output.header;
        plot.push_point(&point)?;
        Ok(vec![plot])
    }

    pub(super) const fn prepared(&self) -> &crate::devices::PreparedRun<'a> {
        &self.prepared
    }

    /// The system linearized at the operating point (re-solved at the last
    /// requested frequency for a `hertz`-dependent circuit).
    pub(crate) const fn system(&self) -> &LinearSystem {
        &self.system
    }

    /// The operating point the system is linearized at (re-solved at the last
    /// requested frequency for a `hertz`-dependent circuit).
    pub(crate) const fn bias(&self) -> &Vector {
        &self.previous
    }

    /// The small-signal state (C's `CKTstate0` after the `MODEINITSMSIG`
    /// load): the zero accepted state.
    pub(crate) const fn state(&self) -> &crate::devices::StateSnapshot {
        &self.state1
    }

    /// Whether the operating point is re-solved at every frequency.
    pub(crate) const fn varies(&self) -> bool {
        self.varies
    }

    /// Whether some device's small-signal load is reassembled at every
    /// frequency ([`crate::devices::Device::small_signal_depends_on_frequency`]).
    pub(crate) const fn reassembles(&self) -> bool {
        self.reassemble
    }

    /// Calls `with` on the small-signal system and its bound spectral
    /// assembly valid at frequency `f`. Only a new load refreshes the plan.
    pub(crate) fn at_frequency<R>(
        &mut self,
        context: &crate::analysis::AnalysisContext,
        f: Real,
        with: impl FnOnce(&LinearSystem, &mut SpectralAssembly) -> SpiceResult<R>,
    ) -> SpiceResult<R> {
        if self.varies {
            let model = context.model_context().with_frequency(f);
            let solved = self.start.solve(
                &self.prepared,
                &model,
                &self.settings,
                Some(&self.previous),
                &mut self.workspace,
            )?;
            self.state1 = self
                .prepared
                .circuit()
                .bias_small_signal_snapshot(&solved.trial)?;
            self.workspace
                .recycle_current(std::mem::replace(&mut self.previous, solved.values));
            self.workspace.recycle_next(solved.next);
            // C repeats MODEINITSMSIG after every frequency-dependent CKTop.
            // Preserve its carried device slots for the next bias and analysis.
            self.prepared
                .record_small_signal_state(&model, &self.previous)?;
            self.prepared.refresh_small_signal_system(
                &model,
                &self.previous,
                &self.state1,
                &mut self.system,
            )?;
        } else if let Some(load) = &self.spectral_load {
            // Only frequency-dependent device laws are evaluated again.
            let model = context.model_context().with_frequency(f);
            self.prepared.refresh_spectral_load(
                &model,
                &self.previous,
                &self.state1,
                load,
                &mut self.system,
            )?;
        }
        let pattern = || self.prepared.circuit().matrix_pattern();
        if let Some(assembly) = &mut self.spectral {
            if self.varies || self.reassemble {
                assembly.refresh(
                    pattern(),
                    &self.system.a,
                    &self.system.e,
                    &self.system.e_groups,
                )?;
            }
        } else {
            self.spectral = Some(SpectralAssembly::bind(
                pattern(),
                &self.system.a,
                &self.system.e,
                &self.system.e_groups,
            )?);
        }
        let assembly = self
            .spectral
            .as_mut()
            .ok_or_else(|| crate::primitives::SpiceError::circuit("missing spectral assembly"))?;
        with(&self.system, assembly)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::{AnalysisContext, AnalysisInput};
    use crate::netlist::{Parser, source::parse_deck_text};
    use crate::primitives::AnalysisKind;
    use std::path::Path;

    fn grid(mode: &str, points: &str, start: &str, stop: &str, kind: GridKind) -> Vec<f64> {
        frequency_grid(
            &[mode.into(), points.into(), start.into(), stop.into()],
            1e-3,
            kind,
        )
        .unwrap()
        .values()
        .collect()
    }

    #[test]
    fn singleton_sweeps_keep_reference_exactness() {
        assert_eq!(grid("dec", "10", "42", "42", GridKind::Ac), [42.]);
        assert_eq!(grid("lin", "2", "1", "100", GridKind::Ac), [1.]);
        assert_eq!(grid("lin", "3", "42", "42", GridKind::Sp), [42.]);
    }

    #[test]
    fn linear_grid_keeps_repeated_addition_and_inclusive_endpoint() {
        assert_eq!(grid("lin", "3", "1", "3", GridKind::Ac), [1., 2., 3.]);
        assert_eq!(grid("lin", "3", "1", "3", GridKind::Sp), [1., 2., 3.]);
    }

    fn carried(circuit: &Circuit) -> Vec<Option<Real>> {
        let history = circuit.state_history().unwrap();
        let mut trial = history.trial();
        let mut values = Vec::new();
        for index in 0..circuit.device_count() {
            let state = history.device_of(&mut trial, index).unwrap();
            values.extend((0..state.len()).map(|slot| state.carried(slot)));
        }
        values
    }

    #[test]
    fn mixed_spectral_load_replays_only_invariant_devices_in_order() {
        let text = "mixed spectral load\nv1 in 0 dc 0.6 ac 1\nr1 in a 50\nt1 a 0 b 0 z0=50 td=3n\nr2 b 0 100\nc1 b 0 10p\nd1 b 0 dm\n.model dm d(is=1e-12 cjo=3p tt=1n)\nl1 b c 10n\nr3 c 0 50\n.end\n";
        let netlist = Parser::new()
            .parse_deck(&parse_deck_text(Path::new("mixed-spectral.cir"), text))
            .unwrap();
        let mut circuit = Circuit::from_netlist(&netlist).unwrap();
        circuit.finalize().unwrap();
        let context = AnalysisContext::default();
        let request = AnalysisInput::with_arguments(AnalysisKind::Ac, ["lin", "5", "1k", "1g"])
            .resolve()
            .unwrap();
        let mut small =
            SmallSignal::prepare(&circuit, &request, &context, request.dc_settings().clone())
                .unwrap();
        assert!(!small.varies() && small.reassembles());
        let metrics = crate::devices::circuit::preparation_metrics::take;
        let _ = metrics();
        let bits = |v: Complex| (v.re.to_bits(), v.im.to_bits());
        for f in [1e3, 1e6, 12.5e6, 250e6, 1e9] {
            let expected = small
                .prepared()
                .small_signal_system_at(
                    &context.model_context().with_frequency(f),
                    small.bias(),
                    Some(small.state()),
                )
                .unwrap();
            assert_eq!(metrics().small_signal_device_loads, circuit.device_count());
            small
                .at_frequency(&context, f, |system, assembly| {
                    assert_eq!(system.a, expected.a);
                    assert_eq!(system.e.triplets(), expected.e.triplets());
                    assert_eq!(system.e_groups, expected.e_groups);
                    assert_eq!(system.ac_rhs(), expected.ac_rhs());
                    let omega = 2. * std::f64::consts::PI * f;
                    let solution = assembly.factorize(omega)?.solve(&system.ac_rhs())?;
                    let reference = ac_matrix(&circuit, &expected, omega)?
                        .factorize()?
                        .solve(&expected.ac_rhs())?;
                    assert!(
                        solution
                            .into_iter()
                            .map(bits)
                            .eq(reference.into_iter().map(bits))
                    );
                    Ok(())
                })
                .unwrap();
            assert_eq!(metrics().small_signal_device_loads, 1);
        }
    }

    #[test]
    fn independent_ac_frequency_tiles_preserve_point_order_and_physical_solution() {
        // Keep the scalar AC driver as the throughput baseline. Exercise
        // the explicit independent batch against the same circuit and plot.
        let text = "RC ladder\nv1 in 0 dc 2 ac 1\nr1 in mid 1k\nc1 mid 0 220n\nr2 mid out 680\nc2 out 0 47n\nr3 out 0 2k\n.end\n";
        let parse = || {
            Parser::new()
                .parse_deck(&parse_deck_text(Path::new("ac-independent.cir"), text))
                .unwrap()
        };
        let context = AnalysisContext::default();
        let request = AnalysisInput::with_arguments(AnalysisKind::Ac, ["lin", "9", "100", "900"])
            .resolve()
            .unwrap();
        let mut reference_circuit = Circuit::from_netlist(&parse()).unwrap();
        reference_circuit
            .set_observations(&["@r1[resistance]".to_owned()])
            .unwrap();
        let reference = request.run(&mut reference_circuit, &context).unwrap();
        assert_eq!(reference.point_count(), 9);
        let mut circuit = Circuit::from_netlist(&parse()).unwrap();
        circuit
            .set_observations(&["@r1[resistance]".to_owned()])
            .unwrap();
        circuit.finalize().unwrap();
        let small =
            SmallSignal::prepare(&circuit, &request, &context, request.dc_settings().clone())
                .unwrap();
        assert!(!small.varies() && !small.reassembles());
        let rhs = small.system().ac_rhs();
        let rhs_lanes = [rhs.as_slice(); 4];
        let mut batch = crate::maths::complex::IndependentComplexBatch::default();
        let frequencies: Vec<_> = (1..=9).map(|index| f64::from(index) * 100.).collect();
        let mut row = 0;
        for tile in frequencies.chunks(4) {
            let matrices = tile
                .iter()
                .map(|&f| ac_matrix(&circuit, small.system(), 2. * std::f64::consts::PI * f))
                .collect::<SpiceResult<Vec<_>>>()
                .unwrap();
            let solved = batch
                .solve(&matrices, &rhs_lanes[..matrices.len()], false)
                .unwrap();
            for (&f, solution) in tile.iter().zip(solved) {
                let mut point = vec![Complex::real(f)];
                point.extend(solution.unwrap());
                point.extend(
                    small
                        .prepared()
                        .observe_parameters(&context.model_context().with_frequency(f))
                        .unwrap(),
                );
                assert_eq!(point.len(), reference.variable_count());
                for (var, &actual) in reference.variables().iter().zip(&point) {
                    let expected = reference.value(&var.name, row).unwrap();
                    let scale = expected.re.abs().max(expected.im.abs()).max(1.);
                    assert!(
                        (actual.re - expected.re).abs() <= 2e-12 * scale,
                        "{} at row {row}: {:?} != {:?}",
                        var.name,
                        actual,
                        expected
                    );
                    assert!(
                        (actual.im - expected.im).abs() <= 2e-12 * scale,
                        "{} at row {row}: {:?} != {:?}",
                        var.name,
                        actual,
                        expected
                    );
                }
                row += 1;
            }
        }
        assert_eq!(row, reference.point_count());
    }

    #[test]
    fn ordinary_operating_point_records_small_signal_state_for_later_analyses() {
        let netlist = Parser::new().parse_deck(&parse_deck_text(
            Path::new("op-state.cir"),
            "BJT operating point\nvcc c 0 5\nvbase b 0 0.3\nq1 c b 0 qmod\n.model qmod npn (is=1e-15 bf=100 rb=100 cjc=2p xcjc=0.5 cjs=3p)\n.end\n",
        )).unwrap();
        let mut circuit = Circuit::from_netlist(&netlist).unwrap();
        let same_bias = Circuit::from_netlist(&netlist).unwrap();
        let context = AnalysisContext::default();
        let request =
            AnalysisInput::with_arguments(AnalysisKind::OperatingPoint, std::iter::empty::<&str>())
                .resolve()
                .unwrap();
        crate::analysis::linear::op(&mut circuit, &request, &context).unwrap();
        let settings = request.dc_settings().clone();
        SmallSignal::prepare(&same_bias, &request, &context, settings).unwrap();
        let expected = carried(&same_bias);
        assert!(expected.iter().flatten().any(|value| *value > 0.));
        assert_eq!(carried(&circuit), expected);
    }

    #[test]
    fn retained_bias_contains_observations_without_changing_the_sweep() {
        let netlist = Parser::new()
            .parse_deck(&parse_deck_text(
                Path::new("retained-bias.cir"),
                "AC with retained bias\nv1 in 0 dc 2 ac 1\nr1 in out 1k\nr2 out 0 1k\n.end\n",
            ))
            .unwrap();
        let mut circuit = Circuit::from_netlist(&netlist).unwrap();
        let mut other = Circuit::from_netlist(&netlist).unwrap();
        let observations = ["@r1[resistance]".to_owned()];
        circuit.set_observations(&observations).unwrap();
        other.set_observations(&observations).unwrap();
        let context = AnalysisContext::default();
        let mut request =
            AnalysisInput::with_arguments(AnalysisKind::Ac, ["lin", "3", "100", "300"]);
        request.keep_op_info = Some(true);
        let request = request.resolve().unwrap();
        let plots = request.run_plots(&mut circuit, &context).unwrap();
        assert_eq!(plots.len(), 2);
        assert_eq!(plots[0].plotname, "AC Operating Point");
        assert_eq!(plots[0].value("v(out)", 0), Some(Complex::real(1.)));
        assert_eq!(
            plots[0].value("@r1[resistance]", 0),
            Some(Complex::real(1000.))
        );
        assert_eq!(plots[1], request.run(&mut other, &context).unwrap());
    }

    #[test]
    fn frequency_dependent_rebias_reapplies_nodesets_like_c() {
        // At 100 Hz the negative bias offset leaves only the negative branch.
        // At 150 Hz the positive branch exists again. C's next MODEINITJCT
        // forces the same nodeset, selecting that branch despite the warm start.
        // Multiplication by the unit AC input exposes the DC bias as gain.
        let netlist = Parser::new().parse_deck(&parse_deck_text(
            Path::new("rebias-nodeset.cir"),
            "hertz latch\nr1 a 0 1k\nb1 0 a i=(2*tanh(4*v(a))-2.5*exp(-((hertz-100)/20)^2)+v(in))/1000\nvin in 0 dc 0 ac 1\nb2 out 0 v=v(a)*v(in)\nr2 out 0 1k\n.nodeset v(a)=2\n.ac lin 3 100 200\n.end\n",
        )).unwrap();
        let config = crate::analysis::RunConfig::from_netlist(&netlist).unwrap();
        let mut circuit = config.circuit(&netlist).unwrap();
        let request = config.plan_for(&netlist.analyses[0]).unwrap();
        let plot = request.run(&mut circuit, &config.context()).unwrap();
        for (row, reference) in [-4.5, 1.995_173_397_137_583_3, 1.999_999_549_823_010_5]
            .into_iter()
            .enumerate()
        {
            let gain = plot.value("v(out)", row).unwrap().re;
            assert!(
                (gain - reference).abs() < 1e-6,
                "row {row}: {gain} vs C {reference}"
            );
        }
    }

    #[test]
    fn frequency_dependent_rebias_refreshes_carried_small_signal_state() {
        let netlist = Parser::new().parse_deck(&parse_deck_text(
            Path::new("rebias.cir"),
            "frequency dependent BJT bias\nb1 c 0 v=5+hertz/100\nvbase b 0 dc 0.3 ac 1\nq1 c b 0 qmod\n.model qmod npn (is=1e-15 bf=100 rb=100 cjc=2p xcjc=0.5 cjs=3p)\n.end\n",
        )).unwrap();
        let circuit = Circuit::from_netlist(&netlist).unwrap();
        let context = AnalysisContext::default();
        let request = AnalysisInput::with_arguments(AnalysisKind::Ac, ["lin", "3", "100", "300"])
            .resolve()
            .unwrap();
        let settings = request.dc_settings().clone();
        let mut small = SmallSignal::prepare(&circuit, &request, &context, settings).unwrap();
        assert!(small.varies());
        let initial = carried(&circuit);
        small.at_frequency(&context, 300., |_, _| Ok(())).unwrap();
        let actual = carried(&circuit);
        circuit
            .record_small_signal_state(&context.model_context().with_frequency(300.), small.bias())
            .unwrap();
        let expected = carried(&circuit);
        assert_ne!(initial, expected);
        assert_eq!(actual, expected);
    }
}

//! Shared load lifecycle for the HFET and MESA families. Device-specific
//! limiting, current equations and matrix/state stamping remain in each model.

use crate::devices::limiting;
use crate::devices::nonlinear::charge::ChargeBranch;
use crate::devices::physical_dae::TaylorContext;
use crate::devices::{AnalysisMode, DeviceState, IterationPhase, StampContext};
use crate::maths::integrator::{Coefficients, Companion};
use crate::primitives::{NodeId, Real, SpiceError, SpiceResult};

/// One ordered real MNA contribution in physical node coordinates.
pub(super) type RealStamp = (NodeId, NodeId, Real);

/// External and intrinsic nodes shared by both prime-prime FET networks.
#[derive(Debug, Clone, Copy)]
pub(super) struct PrimePrimeNodes {
    pub(super) d: NodeId,
    pub(super) g: NodeId,
    pub(super) s: NodeId,
    pub(super) sp: NodeId,
    pub(super) dp: NodeId,
    pub(super) gp: NodeId,
    pub(super) spp: NodeId,
    pub(super) dpp: NodeId,
}

impl PrimePrimeNodes {
    /// Physical series edges in source-code reference order.
    pub(super) const fn series_branches(self) -> [[NodeId; 2]; 5] {
        [
            [self.d, self.dp],
            [self.s, self.sp],
            [self.g, self.gp],
            [self.sp, self.spp],
            [self.dp, self.dpp],
        ]
    }

    /// Aliased nodes have no explicit series branch.
    pub(super) fn series(self, conductances: [Real; 5]) -> [Real; 5] {
        let branches = self.series_branches();
        std::array::from_fn(|i| {
            crate::devices::nonlinear::unaliased_conductance(
                branches[i][0],
                branches[i][1],
                conductances[i],
            )
        })
    }

    /// Ordered symmetric off-diagonals of the prime-prime storage network.
    /// Keep zero and aliased-node contributions until the actual assembler.
    pub(super) fn storage_edges(
        self,
        m: Real,
        [source_series, drain_series]: [Real; 2],
        [source_companion, drain_companion]: [Real; 2],
    ) -> [RealStamp; 8] {
        let branches = [
            ([self.sp, self.spp], source_series),
            ([self.gp, self.spp], source_companion),
            ([self.dp, self.dpp], drain_series),
            ([self.gp, self.dpp], drain_companion),
        ];
        std::array::from_fn(|i| {
            let ([a, b], conductance) = branches[i / 2];
            let (row, col) = if i.is_multiple_of(2) { (a, b) } else { (b, a) };
            (row, col, -m * conductance)
        })
    }

    pub(super) fn gate_entries(self, m: Real, conductance: Real) -> [RealStamp; 3] {
        [
            (self.g, self.g, m * conductance),
            (self.g, self.gp, -m * conductance),
            (self.gp, self.g, -m * conductance),
        ]
    }
}

/// Convert the ordered real entries to the sensitivity reset representation
/// without assembling or allocating an intermediate matrix.
pub(super) fn real_reset_stamps(
    entries: impl Iterator<Item = RealStamp> + Clone,
) -> impl Iterator<Item = crate::devices::sensitivity::ResetStamp> + Clone {
    use crate::devices::sensitivity::{ResetStamp, StampAt, StampPart};
    entries.map(|(a, b, value)| ResetStamp {
        at: StampAt::Nodes(a, b),
        value,
        part: StampPart::Real,
    })
}

/// Gate/drain voltage and current linearization used by the C convergence test.
#[derive(Clone, Copy)]
pub(super) struct Linearization {
    pub(super) voltage: [Real; 2],
    pub(super) gate_current: Real,
    pub(super) drain_current: Real,
    pub(super) transconductance: Real,
    pub(super) output_conductance: Real,
    pub(super) source_conductance: Real,
    pub(super) drain_conductance: Real,
}

impl Linearization {
    /// The common two-junction prediction (HFET1's thermionic cross terms
    /// require its own expression for the limited phase).
    #[expect(
        clippy::suboptimal_flops,
        reason = "preserve C linearization and convergence arithmetic order"
    )]
    pub(super) const fn predict(self, voltage: [Real; 2]) -> [Real; 2] {
        let source_delta = voltage[0] - self.voltage[0];
        let drain_delta = voltage[1] - self.voltage[1];
        let channel_delta = source_delta - drain_delta;
        [
            self.gate_current
                + self.drain_conductance * drain_delta
                + self.source_conductance * source_delta,
            self.drain_current
                + self.transconductance * source_delta
                + self.output_conductance * channel_delta
                - self.drain_conductance * drain_delta,
        ]
    }
}

/// The phase chosen before evaluating a device's physical equations.
#[derive(Debug, Clone, Copy)]
pub(super) enum Start {
    Conditions,
    Exact,
    Fixed,
    HeldOff {
        raw: [Real; 2],
    },
    Limited {
        junction_limited: bool,
        currents: [Real; 2],
    },
}

impl Start {
    /// Select the initial/solved or predicted junction voltages, then invoke
    /// family-specific limiting only with complete finite prior state.
    pub(super) fn select<const N: usize>(
        states: &DeviceState<'_>,
        raw: [Real; 2],
        ic: [Real; 2],
        off: bool,
        voltage_slots: [usize; 2],
        history_slots: [usize; N],
        limit: impl FnOnce([Real; 2], [Real; 2], [Real; N]) -> ([Real; 2], Self),
    ) -> ([Real; 2], Self) {
        if states.initial_conditions() {
            let [vds, vgs] = ic;
            return ([vgs, vgs - vds], Self::Conditions);
        }
        if !states.device_limiting() {
            return (raw, Self::Exact);
        }
        let phase = states.phase();
        let voltage = match phase {
            IterationPhase::Junction => {
                let v = if off { 0. } else { -1. };
                return ([v; 2], Self::Fixed);
            }
            IterationPhase::Fix if off => return ([0.; 2], Self::HeldOff { raw }),
            IterationPhase::Predict => voltage_slots.map(|slot| states.predicted(slot, 1.)),
            IterationPhase::Fix | IterationPhase::Float => raw.map(Some),
        };
        let [Some(source), Some(drain)] = voltage else {
            return (raw, Self::Exact);
        };
        let voltage = [source, drain];
        let read_history = |slot| {
            let old = if phase == IterationPhase::Predict {
                states.accepted(1, slot)
            } else {
                states.iterate(slot)
            };
            old.filter(|value| value.is_finite())
        };
        let [Some(previous_source), Some(previous_drain)] = voltage_slots.map(read_history) else {
            return (voltage, Self::Exact);
        };
        let mut previous = [0.; N];
        for (value, slot) in previous.iter_mut().zip(history_slots) {
            let Some(old) = read_history(slot) else {
                return (voltage, Self::Exact);
            };
            *value = old;
        }
        limit(voltage, [previous_source, previous_drain], previous)
    }

    /// HFET2 and MESA use the same current linearization and two pnjlim calls
    /// followed by fetlim. The model supplies each junction's thermal and
    /// critical voltages and the threshold.
    pub(super) fn limit_junctions(
        voltage: [Real; 2],
        previous: [Real; 2],
        history: [Real; 6],
        thermal: [Real; 2],
        critical: [Real; 2],
        threshold: Real,
    ) -> ([Real; 2], Self) {
        let [
            gate_current,
            drain_current,
            transconductance,
            output_conductance,
            source_conductance,
            drain_conductance,
        ] = history;
        let currents = Linearization {
            voltage: previous,
            gate_current,
            drain_current,
            transconductance,
            output_conductance,
            source_conductance,
            drain_conductance,
        }
        .predict(voltage);
        let source = limiting::pnjlim(voltage[0], previous[0], thermal[0], critical[0]);
        let drain = limiting::pnjlim(voltage[1], previous[1], thermal[1], critical[1]);
        let limited = [
            limiting::fetlim(source.value, previous[0], threshold),
            limiting::fetlim(drain.value, previous[1], threshold),
        ];
        (
            limited,
            Self::Limited {
                junction_limited: source.limited || drain.limited,
                currents,
            },
        )
    }

    pub(super) fn report(
        self,
        states: &mut DeviceState<'_>,
        point: Linearization,
    ) -> SpiceResult<()> {
        let nonconvergent = match self {
            Self::Fixed => true,
            Self::Conditions | Self::Exact => false,
            Self::HeldOff { raw } => states
                .convergence_tolerances()
                .is_some_and(|tolerances| exceeds(point.predict(raw), point, tolerances, false)),
            Self::Limited {
                junction_limited,
                currents,
            } => {
                junction_limited
                    || states
                        .convergence_tolerances()
                        .is_some_and(|tolerances| exceeds(currents, point, tolerances, true))
            }
        };
        if nonconvergent {
            states.report_nonconvergence()?;
        }
        Ok(())
    }
}

/// The limited gate-current comparison is inclusive, unlike the held-off
/// test and the drain-current comparison. Never reorder or fuse C arithmetic.
#[expect(
    clippy::suboptimal_flops,
    reason = "preserve C convergence comparison rounding"
)]
const fn exceeds(
    predicted: [Real; 2],
    point: Linearization,
    tolerances: (Real, Real),
    inclusive_gate: bool,
) -> bool {
    let [gate, drain] = predicted;
    let (relative, absolute) = tolerances;
    let gate_error = (gate - point.gate_current).abs();
    let gate_limit = relative * gate.abs().max(point.gate_current.abs()) + absolute;
    let gate_failed = if inclusive_gate {
        gate_error >= gate_limit
    } else {
        gate_error > gate_limit
    };
    gate_failed
        || (drain - point.drain_current).abs()
            > relative * drain.abs().max(point.drain_current.abs()) + absolute
}

/// Latest accepted finite value, or the same fallback used in the C port.
pub(super) fn accepted(states: &DeviceState<'_>, slot: usize, fallback: Real) -> Real {
    states
        .accepted(1, slot)
        .filter(|value| value.is_finite())
        .unwrap_or(fallback)
}

/// Prime-prime voltages are carried without extrapolation during prediction.
pub(super) fn prime_prime(
    states: &DeviceState<'_>,
    aliased: bool,
    limited: Real,
    slot: usize,
    solved: impl FnOnce() -> Real,
) -> Real {
    if aliased {
        return limited;
    }
    if states.phase() == IterationPhase::Predict {
        return states
            .accepted(1, slot)
            .filter(|value| value.is_finite())
            .unwrap_or_else(solved);
    }
    solved()
}

/// A junction or drain-source storage branch at the trial voltage.
/// Previous drive voltages are read only for incremental loads.
#[derive(Clone, Copy)]
pub(super) struct ChargeInput {
    slot: usize,
    voltage: Real,
    capacitance: Real,
}

impl ChargeInput {
    pub(super) const fn new(slot: usize, voltage: Real, capacitance: Real) -> Self {
        Self {
            slot,
            voltage,
            capacitance,
        }
    }
}

/// State layout common to HFET1 and MESA, before family-specific charges.
pub(super) mod prime_slots {
    pub(in crate::devices::hfet) const VGS: usize = 0;
    pub(in crate::devices::hfet) const VGSPP: usize = 1;
    pub(in crate::devices::hfet) const VGD: usize = 2;
    pub(in crate::devices::hfet) const VGDPP: usize = 3;
    pub(in crate::devices::hfet) const CG: usize = 4;
    pub(in crate::devices::hfet) const CD: usize = 5;
    pub(in crate::devices::hfet) const CGD: usize = 6;
    pub(in crate::devices::hfet) const CGS: usize = 7;
    pub(in crate::devices::hfet) const GM: usize = 8;
    pub(in crate::devices::hfet) const GDS: usize = 9;
    pub(in crate::devices::hfet) const GGS: usize = 10;
    pub(in crate::devices::hfet) const GGD: usize = 11;
    pub(in crate::devices::hfet) const GGSPP: usize = 12;
    pub(in crate::devices::hfet) const GGDPP: usize = 13;
}

/// Report convergence and publish the common state prefix before model-specific
/// charge and cross-conductance writes.
pub(super) fn store_prime_prefix(
    states: &mut DeviceState<'_>,
    start: Start,
    point: Linearization,
    voltage: [Real; 2],
    junction_current: [Real; 2],
) -> SpiceResult<()> {
    use prime_slots as slot;
    start.report(states, point)?;
    for (index, value) in [
        (slot::VGS, point.voltage[0]),
        (slot::VGSPP, voltage[0]),
        (slot::VGD, point.voltage[1]),
        (slot::VGDPP, voltage[1]),
        (slot::CG, point.gate_current),
        (slot::CD, point.drain_current),
        (slot::CGD, junction_current[1]),
        (slot::CGS, junction_current[0]),
        (slot::GM, point.transconductance),
        (slot::GDS, point.output_conductance),
        (slot::GGS, point.source_conductance),
        (slot::GGD, point.drain_conductance),
    ] {
        states.set(index, value)?;
    }
    Ok(())
}

/// The two independently integrated gate branches between the gate-prime
/// and prime-prime nodes, in source then drain order.
#[derive(Clone, Copy)]
pub(super) struct PrimePrimeLoad {
    pub(super) voltage: [Real; 2],
    pub(super) conductance: [Real; 2],
    pub(super) derivative: [Real; 2],
}

/// Charge and optional integration results in the caller's reference order.
pub(super) struct ChargeStep<const N: usize> {
    pub(super) charges: [Real; N],
    pub(super) companions: Option<[Companion; N]>,
}

/// Incremental charge storage shared by the three families. HFET1 supplies
/// an additional drain-source branch. Outside incremental loads, return the
/// initial operating-point integration constants or zero. Read previous
/// voltages before seeding accepted charges; integrate in the supplied order,
/// then seed all derivatives.
pub(super) fn charge_step<const N: usize>(
    states: &mut DeviceState<'_>,
    mode: AnalysisMode,
    integration: Option<&Coefficients>,
    forcing: bool,
    family: &str,
    inputs: [ChargeInput; N],
    previous: impl FnOnce(&DeviceState<'_>) -> [Real; N],
) -> SpiceResult<ChargeStep<N>> {
    if !matches!(mode, AnalysisMode::Transient { .. } | AnalysisMode::DcSweep) {
        let charges =
            if mode == AnalysisMode::OperatingPoint && (forcing || states.initial_conditions()) {
                inputs.map(|input| input.capacitance * input.voltage)
            } else {
                [0.; N]
            };
        return Ok(ChargeStep {
            charges,
            companions: None,
        });
    }
    let previous = previous(states);
    let seed = states.initial_transient() && states.phase() == IterationPhase::Predict;
    if seed {
        for input in inputs {
            ChargeBranch::new(
                input.slot,
                input.capacitance * input.voltage,
                input.capacitance,
            )
            .seed(states)?;
        }
    }
    let branches = std::array::from_fn(|index| {
        let input = inputs[index];
        let charge = input.capacitance.mul_add(
            input.voltage - previous[index],
            accepted(states, input.slot, 0.),
        );
        ChargeBranch::new(input.slot, charge, input.capacitance)
    });
    if seed {
        for branch in branches {
            branch.seed(states)?;
        }
    }
    let mut result = ChargeStep {
        charges: branches.map(|branch| branch.charge),
        companions: None,
    };
    if let Some(coefficients) = integration {
        let AnalysisMode::Transient { dt, .. } = mode else {
            return Err(SpiceError::circuit(format!(
                "{family} charge companion outside transient"
            )));
        };
        #[expect(
            clippy::float_cmp,
            reason = "companion and trial timesteps must agree exactly; retain IEEE equality"
        )]
        let timestep_matches = dt == coefficients.dt();
        if !timestep_matches {
            return Err(SpiceError::circuit(format!(
                "{family} charge timestep mismatch"
            )));
        }
        let mut companions = [Companion {
            derivative: 0.,
            conductance: 0.,
            current: 0.,
        }; N];
        for (companion, branch) in companions.iter_mut().zip(branches) {
            *companion = branch.integrate(states, coefficients)?;
        }
        if seed {
            for (branch, companion) in branches.into_iter().zip(companions) {
                branch.seed_derivative(states, companion.derivative)?;
            }
        }
        result.companions = Some(companions);
    }
    Ok(result)
}

/// The two gate-charge branches with their accepted-voltage history slots.
/// Both the ordinary gate junction and prime-prime storage use this rule.
pub(super) fn gate_charge_step(
    context: &mut StampContext<'_>,
    family: &str,
    charge_slots: [usize; 2],
    voltage_slots: [usize; 2],
    voltage: [Real; 2],
    capacitance: [Real; 2],
) -> SpiceResult<ChargeStep<2>> {
    charge_step(
        &mut context.states,
        context.mode,
        context.integration,
        context.forcing.is_some(),
        family,
        std::array::from_fn(|i| ChargeInput::new(charge_slots[i], voltage[i], capacitance[i])),
        |states| std::array::from_fn(|i| accepted(states, voltage_slots[i], voltage[i])),
    )
}

/// Assemble the ordered physical series-conductance branches.
pub(super) fn stamp_taylor_series<const N: usize>(
    context: &mut TaylorContext<'_>,
    nodes: [[NodeId; 2]; N],
    conductances: [Real; N],
    multiplicity: Real,
) -> SpiceResult<()> {
    for (branch, conductance) in nodes.into_iter().zip(conductances) {
        context.linear_resistor(
            branch.map(|node| context.unknowns.node_row(node)),
            multiplicity * conductance,
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::devices::StateHistory;

    const SLOTS: [usize; 2] = [0, 1];

    #[test]
    fn prime_prime_storage_keeps_order_and_zero_signs_with_aliased_nodes() {
        let n = PrimePrimeNodes {
            d: NodeId::new(1),
            g: NodeId::new(2),
            s: NodeId::new(3),
            sp: NodeId::new(4),
            dp: NodeId::new(5),
            gp: NodeId::new(6),
            spp: NodeId::new(4),
            dpp: NodeId::new(7),
        };
        // The source series branch aliases. Its finite raw conductance
        // becomes +0, and the ordered off-diagonal keeps -0.
        let series = n.series([1., 2., 3., 4., 5.]);
        assert_eq!(series, [1., 2., 3., 0., 5.]);
        let actual = n.storage_edges(2., [series[3], series[4]], [3., -0.]);
        let expected = [
            (n.sp, n.spp, -0_f64),
            (n.spp, n.sp, -0.),
            (n.gp, n.spp, -6.),
            (n.spp, n.gp, -6.),
            (n.dp, n.dpp, -10.),
            (n.dpp, n.dp, -10.),
            (n.gp, n.dpp, 0.),
            (n.dpp, n.gp, 0.),
        ];
        let bits = |(row, col, value): RealStamp| (row, col, value.to_bits());
        assert_eq!(actual.map(bits), expected.map(bits));
    }

    #[test]
    fn initialization_precedes_limiting_and_missing_history_is_exact() {
        let history = StateHistory::new(2);
        let raw = [4., 3.];
        let ic = [2., 1.];
        for (phase, off, conditions, limiting, expected) in [
            (IterationPhase::Junction, false, true, true, [1., -1.]),
            (IterationPhase::Junction, false, false, false, raw),
            (IterationPhase::Junction, false, false, true, [-1.; 2]),
            (IterationPhase::Junction, true, false, true, [0.; 2]),
            (IterationPhase::Fix, true, false, true, [0.; 2]),
            (IterationPhase::Float, false, false, true, raw),
            (IterationPhase::Predict, false, false, true, raw),
        ] {
            let mut trial = history
                .trial_in(phase, None)
                .unwrap()
                .with_initial_conditions(conditions)
                .with_device_limiting(limiting);
            let states = history.device(&mut trial, 0..2).unwrap();
            let (voltage, start) =
                Start::select(&states, raw, ic, off, SLOTS, [], |_, _, _| unreachable!());
            assert_eq!(voltage, expected);
            match (conditions, limiting, phase, off) {
                (true, _, _, _) => assert!(matches!(start, Start::Conditions)),
                (false, false, _, _) => assert!(matches!(start, Start::Exact)),
                (false, true, IterationPhase::Junction, _) => {
                    assert!(matches!(start, Start::Fixed))
                }
                (false, true, IterationPhase::Fix, true) => {
                    assert!(matches!(start, Start::HeldOff { .. }))
                }
                _ => assert!(matches!(start, Start::Exact)),
            }
        }
    }

    #[test]
    fn predicted_voltage_extrapolates_but_prime_prime_carries_latest() {
        let mut history = StateHistory::new(2);
        for values in [[1., 2.], [3., 4.]] {
            let mut trial = history.trial();
            {
                let mut states = history.device(&mut trial, 0..2).unwrap();
                states.set(0, values[0]).unwrap();
                states.set(1, values[1]).unwrap();
            }
            history.commit(trial).unwrap();
        }
        let mut trial = history.trial_in(IterationPhase::Predict, None).unwrap();
        let states = history.device(&mut trial, 0..2).unwrap();
        let (voltage, start) = Start::select(
            &states,
            [7., 8.],
            [0.; 2],
            false,
            SLOTS,
            [],
            |predicted, previous, []| {
                assert_eq!(predicted, [5., 6.]);
                assert_eq!(previous, [3., 4.]);
                (
                    predicted,
                    Start::Limited {
                        junction_limited: false,
                        currents: [0.; 2],
                    },
                )
            },
        );
        assert_eq!(voltage, [5., 6.]);
        assert!(matches!(start, Start::Limited { .. }));
        assert_eq!(
            prime_prime(&states, false, 9., 0, || 7.).to_bits(),
            3_f64.to_bits()
        );
        assert_eq!(
            prime_prime(&states, true, 9., 0, || 7.).to_bits(),
            9_f64.to_bits()
        );
    }

    #[test]
    fn convergence_respects_gate_boundary_and_junction_limiter() {
        let point = Linearization {
            voltage: [0.; 2],
            gate_current: 0.,
            drain_current: 0.,
            transconductance: 0.,
            output_conductance: 0.,
            source_conductance: 1.,
            drain_conductance: 0.,
        };
        let history = StateHistory::new(0);
        for (start, expected) in [
            (Start::HeldOff { raw: [1., 0.] }, false),
            (
                Start::Limited {
                    junction_limited: false,
                    currents: [1., 0.],
                },
                true,
            ),
            (
                Start::Limited {
                    junction_limited: false,
                    currents: [0., 1.],
                },
                false,
            ),
            (
                Start::Limited {
                    junction_limited: true,
                    currents: [0.; 2],
                },
                true,
            ),
            (Start::Fixed, true),
            (Start::Exact, false),
            (Start::Conditions, false),
        ] {
            // Each case must begin with an independent Newton load.
            let mut trial = history
                .trial_in(IterationPhase::Float, None)
                .unwrap()
                .with_convergence_tolerances(0., 1.);
            start
                .report(&mut history.device(&mut trial, 0..0).unwrap(), point)
                .unwrap();
            assert_eq!(trial.is_nonconvergent(), expected);
        }
    }

    #[test]
    fn charge_step_seeds_only_the_requested_operating_point_constants() {
        let history = StateHistory::new(2);
        let inputs = [ChargeInput::new(0, -3., 2.)];
        for (forcing, conditions, expected) in
            [(false, false, 0.), (true, false, -6.), (false, true, -6.)]
        {
            let mut trial = history.trial().with_initial_conditions(conditions);
            let mut states = history.device(&mut trial, 0..2).unwrap();
            let step = charge_step(
                &mut states,
                AnalysisMode::OperatingPoint,
                None,
                forcing,
                "HFET",
                inputs,
                |_| unreachable!("operating point does not read incremental history"),
            )
            .unwrap();
            assert_eq!(step.charges, [expected]);
            assert!(step.companions.is_none());
            assert_eq!(states.accepted(1, 0), None);
        }
    }

    #[test]
    fn incremental_charges_seed_and_integrate_without_accepting_trial() {
        use crate::maths::integrator::{IntegrationMethod, StepHistory};

        let mut history = StateHistory::new(6);
        let mut initial = history.trial();
        {
            let mut states = history.device(&mut initial, 0..6).unwrap();
            for (slot, value) in [2., 1., 4., 2., 8., 3.].into_iter().enumerate() {
                states.set(slot, value).unwrap();
            }
        }
        history.commit(initial).unwrap();
        let inputs = [
            ChargeInput::new(0, 3., 2.),
            ChargeInput::new(2, 4., 3.),
            ChargeInput::new(4, 5., 4.),
        ];
        {
            let mut trial = history.trial();
            let mut states = history.device(&mut trial, 0..6).unwrap();
            let step = charge_step(
                &mut states,
                AnalysisMode::DcSweep,
                None,
                false,
                "HFET1",
                inputs,
                |_| [1., 2., 3.],
            )
            .unwrap();
            assert_eq!(step.charges, [6., 10., 16.]);
            assert!(step.companions.is_none());
            assert_eq!(states.accepted(1, 0), Some(2.));
        }
        let coefficients = StepHistory::new()
            .trial(IntegrationMethod::Trapezoidal, 1, 0.25, 0.5)
            .unwrap();
        {
            let mut trial = history
                .trial_in(IterationPhase::Predict, None)
                .unwrap()
                .with_initial_transient(true);
            let mut states = history.device(&mut trial, 0..6).unwrap();
            let step = charge_step(
                &mut states,
                AnalysisMode::Transient {
                    time: 0.25,
                    dt: 0.25,
                },
                Some(&coefficients),
                false,
                "HFET1",
                inputs,
                |_| [1., 2., 3.],
            )
            .unwrap();
            assert_eq!(step.charges, [10., 18., 28.]);
            let companions = step.companions.unwrap();
            assert_eq!(companions.map(|branch| branch.conductance), [8., 12., 16.]);
            assert_eq!(companions.map(|branch| branch.derivative), [0.; 3]);
            for (slot, charge) in [0, 2, 4].into_iter().zip(step.charges) {
                assert_eq!(states.accepted(1, slot), Some(charge));
                assert_eq!(states.accepted(1, slot + 1), Some(0.));
            }
        }
        assert_eq!(history.accepted(1), Some(&[2., 1., 4., 2., 8., 3.][..]));
    }
}

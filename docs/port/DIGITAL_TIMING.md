# Directional digital propagation

The event queue selects propagation delay from the actual old and requested
`Drive`, not only its logic value. `Delays::paths` takes six finite,
nonnegative times (seconds), in the order LH, HL, LZ, HZ, ZL, ZH. Zero is
an explicit instantaneous transition. Inertial scheduling selects from the
committed drive and transport scheduling from the last requested drive.
The ordinary two-state XSPICE rise/fall rule is unchanged. For explicit
high-impedance paths with an unknown logic endpoint the generic deterministic
policy selects the later of the two possible known transitions. This is not
a min/max timing-window implementation or a dialect-specific timing law.

The `preprocess_logic_event` model accepts either `delay` or `delay_paths`,
never both. The source-bound tri-state kernel and the event engine use all six paths. A voltage DAC accepts
only rise/fall slew times, not impedance propagation delays. This is a deterministic contract, not an interval timing-corner simulation or physical analog drive/load/power model.

## Source-level drive and sequential state

The input vector accepts analog receivers and explicit digital terminals
(`%d`) in source order. A digital input uses the resolved bus directly,
without an analog threshold or an invented voltage. Digital terminal
inversion applies after resolution. Analog receiver hints and thresholds
apply only to the analog inputs.

Operations 17–20 select dual-edge SR/JK/D/T storage; 21–22 select active
high/low tri-state buffers (data then enable); 23–26 are XOR, XNOR,
buffer and inverter. Operations 27–28 select active-high/low gated SR storage with data order set, reset, gate. Both asserted while transparent force the output high but retain an invalid bit; simultaneous release or gate closure then produces X. Bind each complementary physical output with swapped set/reset and preset/clear roles, its own initial bit, and independent directional paths. For invalid simultaneous async assertions, the output and retained state are separately declared. `strength=1` is resistive, `strength=2` is strong.
Disabled tri-state output disconnects; an unknown enable is represented
by an uncertain connected drive, since the current three-valued engine
cannot represent a conditional drive. `ic=2` initializes storage to X.
The optional `async_policy=[preset_active clear_active both_output both_retained]`
adds preset and clear after the clock and any edge-enable ports. Active levels are 0 or 1,
simultaneous output and retained bit independently select 0, 1 or 2 (unknown). Async controls dominate capture;
clock history advances while they are asserted. Ambiguous clock transitions
and uncertain set/reset/enable inputs retain known results when every
possible binary outcome agrees.

Dual-edge storage optionally declares `edge_enable=[positive_active negative_active]`
with binary active levels. Its input order is data ports, clock, positive-edge
enable, negative-edge enable, then optional preset and clear. Each enable
qualifies only its corresponding capture; changing an enable does not generate
a clock transition. With no enable declaration, both edges are unconditional.

These are explicit generic primitives. The ideal voltage bridge remains a
logic observation/conversion (X or a completely undriven net maps to the
midpoint). It is not a physical tri-state analog output; a finite-resistance,
power-referenced drive bridge requires its own electrical binding. Source-dependent path delay windows remain separate work.


## Sequential timing constraints

Optional vectors, in seconds, specify a deterministic contract over resolved
input transitions. `timing_setup` and `timing_hold` each contain one interval
per data port. `timing_clock_min=[low high]` specifies minimum observed clock
or gate widths. `timing_async_min=[preset clear]` specifies minimum asserted
widths, and `timing_recovery=[preset clear]` specifies release-to-capture
intervals. `timing_enable_setup` and `timing_enable_hold` each contain two
intervals in positive-/negative-edge order and require explicit edge-enable
ports. The relevant enable has a setup check even at a disabled edge; its
hold check and the data aperture apply only to a possible capture. Async
assertion suppresses these synchronous checks. Enable checks use the setup
and hold violation policies respectively. A transparent latch checks setup/hold at its closing edge. Initial
logic levels establish state but do not claim a transition prior to time zero.
Exact deadline equality passes, including explicitly disabled zero intervals.
Known asserted asynchronous controls supersede synchronous captures.

`timing_violation=[setup hold clock_width async_width recovery]` selects
independent policies for the five check families in that order. Each entry
is `0` (default: reject acceptance of the offending candidate, not its
speculative evaluation), `1` (diagnose and invalidate affected storage to X),
or `2` (diagnose without changing the ideal logical result). The binding
accepts normalized nonnegative timing intervals: source-specific validation
and any prescribed clamping of source parameters belongs to the producer. Diagnostic
records carry the flattened instance name, physical time, delta, input port,
observed interval and required interval. Only accepted event transactions
publish them; analog Newton retries cannot duplicate warnings. Successful
mixed analyses expose them through `Circuit::last_digital_diagnostics` and
batch/control output. These policies are generic: a source dialect selects the policy for each
check family only after its timing semantics have been independently established.

## Physical output conductance

`a1 q %gd(out supply) drive` with
`.model drive preprocess_logic_conductance(conductance=[...])` selects
one of seven nonnegative conductances in siemens from the resolved drive:
strong L/H/X, resistive L/H/X, then Z. Inversion exchanges L and H within
each strength; the X and Z entries remain unchanged. Zero is exactly open
circuit. The branch stamps conductance between the specified physical
terminals, not an ideal source or a ground-referenced voltage. Two such
branches to real supply rails implement a powered push-pull stage with
independent resistances. Ordinary R/C devices supply input loading,
leakage and storage; supply currents follow Kirchhoff's laws. Accepted
strength-only transitions are electrical breakpoints when their conductance
differs. No DAC approximation or implicit pull resistor is used.

## Causal propagation paths

`delay_paths=[LH HL]` is the binary two-path form; the six-entry form also
binds the four impedance paths. Clocked storage interprets the primary
pair as clock-to-output; transparent storage interprets it as data-to-output.
`delay_gate=[LH HL]` selects gate-to-output, and `delay_preset` and
`delay_clear` select the respective asynchronous control paths. Omitted
causal paths inherit the primary pair; explicit zero does not inherit.
Transparent latches also accept `async_policy` and the trailing preset/clear
ports. The native model selects the cause of the requested output change
before applying inertial/transport scheduling, so unrelated input evaluations
cannot replace an outstanding causal deadline. Simultaneous ambiguous causes
select the latest participating path in this deterministic contract, with
known active asynchronous controls dominating a normal capture. It does not
assert a particular source vendor's simultaneous-event policy.

## Ordinal drive and digital fanout loading

`strength_paths=[L H X]` selects explicit 0–63 drive ranks by output logic
state. Rank 0 disconnects without erasing the model's requested logical
state, enabling open-drain outputs. `override_margin` (1–63, default 1)
is the minimum ordinal difference needed to override a conflicting
connected driver; declarations on one output net must agree. Resolution
compares the maximum rank of each possible state against the strongest,
independently of iteration order. `strength=1` and `strength=2` designate
the lowest connected and forcing ranks; they cannot be combined with
`strength_paths`. The seven-value conductance bridge explicitly groups
ranks 1–62 in the resistive class and rank 63 in the forcing class.
The engine does not infer a resistance from an ordinal or choose a
source dialect's quantization/overdrive conversion.

For logic-event gates, `input_capacitance=[...]` declares one digital
input capacitance per terminal; `output_capacitance` declares output
capacitance. Ordered range receivers also support `output_capacitance`,
and conductance bridges accept a scalar `input_capacitance` for their
single digital terminal. A physical driver represented by two
conductance branches must declare its digital input capacitance only
once. Range receivers may declare the same net-wide `override_margin`
and `zero_rank_competes` policies as logic gates. All declarations on
the same net must agree. The flattened topology sums every attached
digital terminal occurrence once,
including multiple pins on one net and inactive output drivers. The
optional `load_resistance=[R_L R_H R_Z]` requests additive delay
`R_target * C_total * ln(2)` on each nonzero propagation path, including
causal paths. All values are finite and nonnegative. An explicitly
zero propagation path remains zero. Optional positive `delay_grid_frequency`
quantizes nominal and loading delay components independently to integer
base-clock ticks (nearest, ties to even). A canonical clock event followed
by a deterministic quantized delay lands on the canonical sum of the
integer ticks, so equal clock paths reconverge at the same physical time.
A continuous off-grid origin is not snapped to the clock. Uncertain timing
windows retain their interval expressions and causal correlations rather than
being collapsed into a single clock event. Analog receiver capacitance belongs
in physical circuit elements, not the digital timing approximation.
This is a fixed-topology fanout loading model; it does not replace
analog RC dynamics or infer source-specific converter switching offsets.

## Causal timing-window algebra

The independent `analysis::digital::timing` layer represents propagation
intervals as persistent arrival expressions, with explicitly identified
uncertainty origins. Fanout shares ancestry. Reconvergent relative-time
comparisons cancel shared delays before bounding independent uncertainty;
earliest/latest joins preserve all input expressions. Affine comparisons
are exact in the mathematical model; joins provide enclosures, not
necessarily tight bounds. Comparison work is explicitly bounded, and
deep expressions are released iteratively.

For example, a common arrival in [15,30] followed by data delay [10,30]
and clock delay [40,60] gives data arrival [25,60] and clock arrival
[55,90]. Independent absolute comparisons would permit a negative
setup interval; the shared-origin comparison gives [10,50].

The native guarded event executor carries the actual joint physical
state of the circuit, not R/F envelopes. Each feasible branch holds
its own resolved drivers, logical storage and pending requests. Exact
and bounded propagation paths coexist in this executor without topology
rewriting. Direct bounded networks use `GuardedEngine`; source-bound
mixed-signal topology selects the guarded executor when any model
declares bounded timing. The ordinary `Engine` is the exact-time
specialization and cannot bind a bounded-only model.

## Pulse qualification and directional ambiguity

The deterministic event kernel distinguishes stable L/H, X, and the two
directional uncertainty phases R/F. Gates propagate the direction when the
known pre-phase and post-phase Boolean results permit it; a controlling
stable input still suppresses ambiguity. Clocked storage retains possible
leading/trailing capture alternatives, rather than treating an R/F marker
as a definite clock edge. A pulse that may have toggled a dual-edge T
flip-flop twice can restore its original known value when it ends.

An optional `pulse_reject` time selects a transactional pulse policy
instead of the explicit `inertial` selector. If a desired output changes
again before its propagation deadline, an excursion shorter than the
rejection threshold is suppressed. A nonzero excursion at or above the
threshold emits R or F at its original propagation deadline when its
connected binary endpoints establish a direction, otherwise X. A
transition persisting through the deadline is definite (including exact
deadline equality). A later earlier-due transition supersedes pending
deliveries under the usual queue ordering law. No event time is moved
backward and trial rollback includes every pending pulse. This implements
the short-pulse distinction illustrated by the PSpice user guide, chapter
7. In a bounded network, the candidate deadline and stimulus width are
physical expressions. The executor partitions on deadline delivery
and the exact width predicate, preserving every feasible result:
suppressed excursion, qualified directional pulse, or definite level.
An explicitly generated R/F is a native branch-local symbol (also
available from a declared range receiver), not an observation envelope
fed back into logic. Later-qualified deliveries supersede older pending
symbols; every pending candidate participates in trial rollback.

Ideal voltage observations and the four-state HDL interface explicitly
project R/F to unknown at their representation boundary. A physical
conductance bridge does not silently do so: extend the existing
seven-entry conductance table with four additional entries (strong R,
strong F, resistive R, resistive F) to bind directional states. Missing
R/F entries diagnose a directional phase at runtime. Inverted terminals
exchange R and F as well as L and H.

## Ordered differential-voltage receivers

A source-bound `preprocess_logic_range` instance connects one analog
voltage (single-ended or differential) to one digital net. Its `ranges`
vector contains ordered groups of four finite numbers: inclusive minimum
voltage, inclusive maximum voltage, logic code (0=L, 1=H, 2=X, 3=R,
4=F) and explicit ordinal strength. A zero strength is disconnected.
Range order is retained, including overlapping intervals and duplicate
logic labels. `initial_range` supplies the bias scan origin (default 0).
A sample contained in the current range does not switch; otherwise the
search proceeds cyclically from that range.

A gap uses one explicit policy: `gap_policy=0` rejects a final candidate
(default); `gap_policy=1` selects the nearest interval (ties use the cyclic
scan order); `gap_drive=[logic rank]` selects an explicit fallback and
retains the preceding scan origin. Gap entry or nearest-index changes
generate typed accepted diagnostics, with voltage and selected range,
rather than warning at every analog sample. During mixed bias settlement
gap diagnostics are provisional until the final bias is accepted. Range
identity changes trigger crossing localization even if the output drive
does not change. The index is held per occurrence and committed together
with the converged analog/event point. Rejected trials cannot change it.

An optional positive `sample_frequency` selects a base observation
clock. `sample_stride` is a positive integer number of base ticks per
observation (default 1). Canonical times are (k * stride)/frequency,
where k is a nonnegative integer index. Retaining the base frequency
rather than dividing it by the stride preserves common-clock event
identity. Between ticks the accepted range identity remains unchanged.
The analog solver localizes relevant crossings to the first observable
tick; excursions completed between samples do not request digital
transitions. Continuous receivers omit this parameter. The bias
scan still occurs at time zero.

The generic ordered-range rule corresponds to the cyclic search described
in the PSpice reference guide (digital/analog interface devices). Initial
index and nearest tie behavior are explicit generic choices pending
source-specific qualification. Converter input resistance and capacitance
are ordinary physical elements; this receiver does not replace them with
a digital approximation.

## Overlapping physical arrivals

Overlapping absolute intervals alone do not prove any logical ambiguity.
The guarded queue partitions by actual physical order, including equality
and supersession by newer transport requests. Each branch resolves its
drivers and propagates only physical transitions. Optional pulses retain
their joint conditions; an overlap of independent bounds is not a timing
violation. Observations report the feasible drive set, not a fictional
extra transition or a cumulative-overlap warning.

## Physical electrical realization

A conductance bridge can use `conductance_by_rank` instead of the
explicit grouped `conductance` table. Supply Z first, followed by
L/H/X/R/F conductances in siemens for each connected rank in ascending
order. Rank-specific tables are shared by occurrences, with inversion
applied at each port. A strength rank is not itself a resistance law.

For a physical driver whose resistance depends on the state rather than
rank, use `conductance_by_state=[state conductance ...]`. Codes 0–5
identify L, H, X, R, F and Z respectively. Only explicitly declared
states exist. Duplicate codes, nonfinite or negative conductance and an
empty table are invalid. An unmodeled state fails when a converged bias
point or an accepted event requests it; an intermediate bias iterate is
not an accepted request. Optional `initial_state` must select a declared
state. It overrides the bias conductance until the actual digital state
label changes, not merely its strength. Both the initial hold and the
conductance ramp belong to the same rollback-safe accepted event state.

An optional `resistance_duration=[L H X R F Z]` vector in seconds and
`resistance_shape` (positive, dimensionless duration/time-constant
ratio) describe a finite exponential transition in resistance, not
conductance. Both are required when the law is selected. For duration
D and shape s, at normalized time u=(t-t0)/D the resistance is

```text
w = (1 - exp(-s*u)) / (1 - exp(-s))
R(t) = (1-w)*R(t0) + w*Rtarget
G(t) = 1/R(t)
```

The transition begins with the actual resistance at the accepted event,
including an interrupted ramp, and reaches the target exactly at t0+D.
A zero duration selects an immediate change. All table entries must
represent finite positive resistances if any nonzero resistance duration
is requested; an ideal open is not a finite resistance. The plain
conductance table continues to support exact open branches.

Alternatively select `resistance_geometric=1` with the same duration
vector and no `resistance_shape`. This is a constant logarithmic
resistance slope:

```text
R(t) = exp((1-u)*ln(R(t0)) + u*ln(Rtarget))
G(t) = 1/R(t)
```

The two laws are distinct; a geometric slew uses neither an inferred
exponential shape nor an approximation by a normalized resistance
exponential. Both preserve continuity on interruption and the exact
destination at the declared endpoint. When the driver operates on a
physical clock lattice, `resistance_clock_frequency` identifies its
base frequency. A transition that begins at a canonical clock tick
and lasts an integral number of ticks ends at the canonical destination
tick. Fractional durations retain their continuous value; they are not
quantized. Off-grid event origins are not snapped to the lattice.

To represent charge storage, elaborate each driver onto its own digital
net and connect the corresponding physical rail branches to the common
analog node. Place the actual capacitances and leakage branches on that
node, then use an ordered voltage receiver to obtain the digital value
where needed. Resolving ordinal strengths first would discard parallel
drive paths, and storing the last logical value would discard leakage.
The physical RC network retains charge independently of the digital
event history.

Both bounded and exact paths are evaluated on actual branch-local
physical input groups. Equal-time changes settle together; separate
physical groups preserve the full request sequence. Gates, tri-state
connections, and sequential storage share the same native logic law.

For clocked storage, `delay_preset_windows` and `delay_clear_windows`
are independent bounded propagation tables. As with `delay_windows`,
each takes four directional bounds (rise min/max, fall min/max) or
twelve bounds for all six paths. An omitted primary bounded table uses
the explicitly declared exact primary delay. Exact secondary path tables
accept two or six values; each secondary path has exactly one declaration.
When both asynchronous controls assert at the same causal instant, their
two propagation expressions are joined by latest arrival. Resistive
loading applies independently to each declared path.

An exact-delay descendant carries the incoming physical expression
through its native propagation law. Explicit transport and inertial
policies retain their own supersession and cancellation semantics.
A bounded model defaults to transport; `inertial=1` selects branch-local
inertial cancellation. A logical transition that persists to its propagation
deadline qualifies, including a simultaneous reversal; only earlier reversals
cancel it. A qualified analog receiver's own inertial output can still be
cancelled by a same-time receiver sample. An explicit `pulse_reject` selects the distinct
branch-local qualification policy described above, independently of
whether propagation intervals are exact or bounded. Models with no
native guarded timing law are rejected rather than evaluated at a
guessed scalar time.

## Level-sensitive storage and conditional ordering

Enabled storage and SR latches use the same logical-state transition
kernel as deterministic storage, with bounded primary, gate, preset and
clear propagation paths. Transparent storage captures its closing edge
for setup, hold and recovery checks; independent gate pulse-width and
asynchronous pulse-width checks share the correlation-aware sequential
constraint implementation. Rank-only changes update the electrical
endpoint identity without discarding the preceding logical edge.

An order partition retains each physically distinct ordering, including
simultaneous groups, as a conjunction of exact arrival comparisons.
Relative enclosures and strict-order-cycle detection eliminate simple
contradictions; exact integer affine feasibility then establishes a
jointly feasible origin assignment for each retained case. For a concrete joint assignment,
exact weighted-product sums evaluate min/max and shared affine paths,
so one and only one order case is selected without sub-ULP time-order
loss. The same native reducer evaluates each case's logical output
request sequence. A later-posted arrival suppresses older events that
would otherwise occur after it; same-time announcement delta groups
retain the explicit native ordering convention.

Every feasible branch retains the actual requested storage value and
sequential timing history through subsequent events. Distinct outcomes
are not replaced by a single X storage value at an observation boundary.
Rank-only input changes preserve prior logical-edge timestamps. An
asynchronous capture mask and its timing checks are evaluated in the
same branch.

### Exact joint feasibility and observation projection

Order cases are pruned by exact affine feasibility, rather than only
pairwise relative enclosures. Binary64 constants become integers in
units of the smallest subnormal. Shared origins are real variables
bounded by [0,1]. Integer Fourier–Motzkin elimination preserves strict
and non-strict inequalities without epsilon tests. A min/max expression
uses one selected child and its defining inequalities; shared nodes
reuse that selector. A work budget bounds enumeration and integer
arithmetic, with explicit failure on exhaustion.

For an observation at an unspecified time, retain time as one variable
and eliminate every delay origin. This projects each guarded branch
onto the representable physical-time axis, including interior endpoints
created by correlated constraints (not just unconditional arrival
bounds). Strict rational endpoints are converted using exact integer
comparisons to the first or last satisfying binary64 observation.
Intervals are merged only when adjacent on that lattice. Feasibility
over real origins and exact projection onto representable observation
times are distinct operations.

Guarded transport traces retain posting order separately from physical
arrival order. At a concrete observation, the newest posted request
that has arrived determines the drive; an older late request cannot
resurrect an obsolete value. The guard partition composes through exact
conjunction, so two reconverging copies of an uncertainty do not
generate independent alternatives. Projection of a trace considers the
selected request delivered and every later-posted request undelivered;
the initial drive requires all requests undelivered. An interval sweep
produces the exact feasible drive set at every representable observation.
The symbolic branches remain available to downstream model evaluation;
the feasible drive set is an observation, not a substitute for them.

### Guarded delivery and capture

The symbolic queue partitions on the earliest physical event group and
then on same-time delta ordering. A positive propagation delay starts
at delta zero; an exactly zero delay follows the causal group. Only the
earliest feasible group needs its delta resolved. Transport deliveries
respect posting order even when physical delays reorder requests.
Inertial qualification can cancel pending requests within a guarded
branch without canceling the corresponding request in other feasible
branches. Coincident input/deadline delivery has an explicit equality
policy.

An incremental guarded frontier retains both its pending events and
branch-local state across an observation horizon. External requests
may be announced at or after the accepted observation. Equal-time
announcements follow the last settled group in each branch. The
executor rejects a noncausal reducer, bounds work and delta cycles,
and retains the original frontier if a speculative advance fails.
The source-bound mixed-signal event engine observes this frontier:
electrical target changes determine analog breakpoints, while projected
drives never feed back into the native logical state. Repeated
observation-only cuts replay from the last causal anchor rather than
accumulating artificial timing partitions. A quiescent complete
partition may be collapsed only when all live model state agrees.

Native clocked capture now selects each port's latest physically
visible request by a priority guard (the request must have arrived,
and every later-posted request must be absent). It composes all port
partitions before evaluating storage, so correlated data and control
signals cannot fabricate an impossible combination. In particular,
a masked synchronous capture requires a joint realization in which
both asynchronous controls are inactive.

Setup, hold, recovery and pulse-width checks use the inexpensive
relative enclosure first, then exact joint feasibility if that
enclosure cannot classify the requirement. Separation comparisons
retain the required interval as an exact affine constant rather than
rounding it into an absolute event deadline. The reported elapsed
range remains a sound enclosure, while violation certainty is based
on feasibility of the violation and its complement. This improves
the current arrival-aware engine without claiming that it preserves
all divergent stored states across subsequent captures.

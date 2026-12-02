# Native event-driven mixed-signal execution

The native event network is separate from the analog MNA unknown space.
A model implements the typed `CodeModel` interface with cloneable per-instance
state and a port schema separating differential analog voltage and digital
event domains. Models receive resolved logic and an event context, and return output
drives and propagation policies. The network resolves all simultaneous drivers
before evaluating affected models; insertion sequence disambiguates same-driver
updates. Physical time, delta cycle, and insertion sequence order the queue.
Strong drives dominate resistive drives; equal-strength disagreement resolves to
unknown. Undriven nets are high impedance.

An `Engine` transaction owns its event queue, cancellation index, resolved nets,
model states, and work counters. Dropping the transaction discards all trial
changes. Transport output scheduling supersedes later queued transitions on
the same output; inertial scheduling additionally cancels pending pulses.
Event and delta-cycle limits report an error instead of silently truncating
oscillation. Initial event evaluation is at time zero without propagation delay.
External event identifiers cannot alias events created after rollback.

`mixed_signal_transient` binds differential ADC inputs and differential ideal
voltage DAC outputs to the ordinary companion transient driver. Initialization
settles analog bias and digital outputs before committing history. Candidate ADC
crossings shorten the proposed step and force a fresh analog solve. A DAC ramp
is read-only during Newton iteration; event state and new ramps commit only
after the analog point is accepted. A rejected trial cannot consume events,
change digital state or advance the output ramp. Digital work counters are
separate from analog transient statistics. Before Newton, the driver previews
queued events transactionally until the first settled DAC target change, or
the proposed step endpoint. Unrelated digital events do not force analog
steps. An accepted preview is reused rather than evaluated again. DAC slew
times describe a full-scale
transition, including when a new target interrupts a partial transition.

The implementation is a native typed execution interface, not a C plugin
loader. Legacy C code models rely on C runtime callbacks, mutable state
storage, and host integration conventions, not just a pure numerical function
signature. Loading them directly would require an additional unsafe ABI and
runtime isolation layer with its own state and rollback semantics. Keep that
outside the native execution interface; prefer translating supported model
equations into typed Rust kernels. Behavioral references: upstream XSPICE `evt/evtiter.c`,
`evt/evtqueue.c`, `evt/evtbackup.c`, and the code models
`d_and`, `d_dff`, `adc_bridge`, and `dac_bridge`. The API currently
provides combinational gates, a rising-edge D flip-flop (D and clock, Q and complement; no asynchronous
set/reset), comparator/Schmitt
ADC sampling and voltage DAC ramps. Native analog voltage equations provide
gain, one-pole low-pass and unsaturated integrator kernels. They reuse the
companion charge-history and truncation machinery, expose the affine AC pencil,
and explicitly declare no intrinsic noise. Integrators initialize their
output at the supplied bias value; their AC pencil uses the dynamic equation.
Arbitrary nonlinear analog model kernels, additional sequential models,
mixed-signal UIC, periodic shooting, and mixed-signal AC and noise are not
implemented by this interface.
ADC crossing detection is based on accepted and trial endpoint samples;
nonmonotone crossings wholly within one analog step require a suitable analog
maximum timestep.

## Deck-bound mixed-domain models

The parser and writer retain ordered typed scalar and vector A-instance
ports. Lexical model schemas supply default types, define grouping and
polarity, and validate scalar/array parameter values after scoped expression
realization. Analog and digital nets have independent hierarchical identities;
a digital node named `gnd` is not analog ground. Rational transfer models
continue using the analog backend.

`preprocess_logic_event` binds qualified analog receivers to the native
transactional event network, with AND, OR, NAND, NOR and reset-dominant,
set-dominant and hold-on-equal latches (operations 0–6), rising/falling-edge
SR/JK/D/T storage (7–14), and active-high/low transparent latches (15–16).
Clocked storage retains the most recent logical capture independently of
its pending output propagation; no startup edge is invented. Strict threshold
comparisons retain the previous receiver state at equality and between
thresholds. Each input has independent inversion and initial receiver state.
Transport changes schedule delayed output events; inertial changes commit
only after the requested state survives its deadline. Same-time receiver
updates precede the corresponding timer, so equal-width pulses cancel.
`preprocess_logic_voltage` is an ideal differential voltage bridge with
independently specified rails (including reversed/equal rails). The unknown
state produces their midpoint. Ordinary OP and transient plans construct a
fresh event engine from the immutable bound topology; unsupported mixed
analysis kinds fail explicitly. Analog-only circuits construct no event
network. Separate accepted event counters are available via
`Circuit::last_digital_stats`.

Operations outside 0–16 are rejected rather than approximated.
The `preprocess_timed_switch` descriptor binds the native conductance
kernel described below.

## Numerical verification

The native tests exercise simultaneous drive resolution, transactional rollback
and stale cancellation handles, inertial and transport delays, bounded delta
cycles, ADC threshold boundaries, DAC slew, a closed-loop RC Schmitt oscillator,
and an ADC/DFF/DAC sequential circuit with unknown clock and data states.
A constant-DAC circuit with 10,000 unrelated digital events has exactly the
same accepted time grid and analog work counters as the event-free circuit.
Gain, filter and integrator tests check both transient history and complex AC
response against their analytical equations.

The opt-in XSPICE comparison tests in `tests/digital_events.rs` run an
independent ngspice binary. On ngspice 47, a 100 µs RC Schmitt oscillator with
1 µs combined propagation delay and 1 µs full-scale DAC slew had seven
transition midpoints agreeing within 128 ns (native maximum step 500 ns,
reference maximum step 50 ns). A sequential ADC/DFF/DAC circuit agreed on
all tested settled levels and transition midpoints within 15 ns (reference
maximum step 5 ns). These tolerances include the reference's analog-step
threshold sampling error; they do not require identical internal time grids.

Run the native tests with `cargo +nightly test --locked --test digital_events`.
For the live reference, set `NGSPICE_BIN` to an XSPICE-enabled ngspice binary
and run the same command with `-- --ignored`.

The source-level tests in `tests/native_mixed_signal.rs` additionally compare
synthetic circuits with independent ngspice-47 reference traces. The
28-configuration logic matrix matches all 308 sampled voltages to
2.23e-16 V and all 83 transition times to 8.48e-22 s on the tested decks.
Reference provenance and regeneration instructions are in
`tests/fixtures/native-logic/README.md`.

## Timed conductance events

The prepared `preprocess_timed_switch` source descriptor binds a physical
conductance with an unloaded single-ended/differential voltage receiver
(`%v`, `%vd`), an ideal zero-voltage current sensor (`%i`, `%id`), or
an existing named branch (`%vnam(name)`), and a differential conducting
branch. Current is signed from the first control terminal to the second;
the single-ended sensor references ground. A named branch is sampled
directly without inserting a sensor or another electrical branch.
Independent input loading remains an ordinary circuit element. Each instance retains nine finite history slots: the previous time/control,
phase anchor time and phase, target, requested direction, optional earliest
deadline, fixed zero-time bias reference, and falling-threshold contact flag.
Transport devices additionally retain variable-length pending event history
owned by the run, shared until mutation and committed atomically with the
scalar slots. No fixed event capacity or speculative event mutation is used. A warm-started DC point selects its
reference from the previous accepted point, not intermediate Newton iterates;
a fresh operating-point initialization uses the model hint. Newton candidates
derive a new state exclusively from the preceding accepted state.

The logarithmic conductance law interpolates smoothly between exact
reciprocal-resistance rails. DC qualifies the initial hint with strict
threshold comparisons by default. The explicit Boolean `inclusive_rise=1`
selects an inclusive off-to-on comparison at the upper threshold, while
the on-to-off comparison remains strict. This applies to zero and nonzero
propagation delays, independently of transition shape or cancellation policy.
AC freezes the converged conductance with no
incremental control-to-branch gain. No fictitious storage or conductance
floor is introduced. The frozen conducting branch contributes thermal
current noise with spectral density `4 k T G` in either mode.

The explicit Boolean model parameter `instantaneous=1` selects an abrupt
transition instead of a finite slew. The optional integer `delay_policy`
selects generic deadline-first inertial scheduling (1, the default),
transport scheduling (2), or exact zero-delay only (0). The latter rejects a nonzero bound TD rather
than guessing an unqualified source cancellation law. `TD_ON` and `TD_OFF` remain
the directional propagation delays; `TON` and `TOFF` must be omitted in
this mode. In inertial mode short requests cancel, but a pending deadline
coincident with a reversing threshold crossing commits before the reversal
is scheduled. Transport retains every receiver transition, sorted by
physical deadline and receiver-edge order at equal deadlines; directional
delays may reorder deadlines.
This deadline-first policy is independently qualified against the built-in
ngspice digital inertial buffer. It is not a claim that every external
dialect uses this event policy. The default finite-slew mode retains its
existing crossing-first cancellation rule.

The separate integer `threshold_policy=1` requires instantaneous transport
and selects an inclusive upper threshold in DC, independent of the previous
bias. At zero propagation delay the receiver uses an inclusive upper and
strict lower comparison. For nonzero propagation delay, the armed threshold
can be reached in either direction; a falling root is counted once, and a
finite equality dwell rearms a downward departure. This policy is distinct
from the ordinary Schmitt receiver (`threshold_policy=0`, default) and cannot
be combined with `inclusive_rise`. It represents exact crossings, not a
vendor integrator's numerical near-miss extrapolation; no voltage epsilon is
added. Near-miss behavior is not yet qualified as vendor-equivalent.

An opt-in device-local event interface lets the existing transient
driver land on accepted deadlines and ramp endpoints, and localize
crossings before publishing a candidate. The driver pre-indexes event
sources, uses exact source boundaries rather than the coalescing
breakpoint table for those circuits, and reports probe/retry/landing
counts separately. Rejected trials cannot change device memory. The
refined receiver sample is taken from the converged solution. Between
known source boundaries a nonmonotone control excursion that crosses
both thresholds without a sampled indication can remain undetected;
timestep refinement is required for such an excitation. TIMETOL is
localization tolerance, not a physical delay or breakpoint merge distance.

## Physical resistor ladder and complementary output stage

The native `resistor_ladder_dac` takes differential data receivers (least
significant first), a differential enable receiver, reference, return, and
output. A strictly positive differential input selects the high state; equality
selects low. The material resistance and optional high termination determine
the complete three-terminal conductance matrix, including reference loading.
`off_conductance` and `isolation_conductance` select the disconnected
network (both default to zero). The optional Boolean vector `initial_bits`
(one entry per data receiver) and Boolean `initial_power` override physical
receiver states at bias/startup. Subsequent samples are held only in
solver-owned accepted/trial history. `timetol` bounds localization of
trial-discovered crossings; it is not propagation delay. `thermal=0`
explicitly disables ladder thermal noise (enabled by default).

```spice
Aword %vd[(b0 threshold) (b1 threshold)] %vd(enable threshold) ref ret target ladder
.model ladder resistor_ladder_dac(resistance=1k high_termination=0 off_conductance=1p isolation_conductance=0.1p)
Abuffer %vd(enable threshold) target vdd ret out driver
.model driver complementary_driver(resistance=10 crossover=1m compliance=0.5 leakage=1f ac_clamp=0 ac_compliance_scale=1)
Cpositive target vdd 1n
Cnegative target ret 2n
```

With no buffer, the ladder output is the external output. With a buffer the
target is an ordinary internal circuit node, so capacitance and damping can be
connected to the desired rails using ordinary native components. Neither model
discards terminal currents. The ordinary instance current measures current
entering the output; the secondary current coordinate measures current entering
the reference (ladder) or positive supply (buffer). Negative/return current
follows KCL. The buffer Newton Jacobian always uses the exact material
derivative; `ac_clamp` and `ac_compliance_scale` select the small-signal tangent
explicitly. Optional independent `voltage_noise` (V/sqrt(Hz)) and
`current_noise` (A/sqrt(Hz)) generators use explicit command and input/output
injection. `noise_clamp` selects the command-noise tangent independently.

## Physical rail-powered combinational gates

The source-neutral electrical interface is:

```spice
a1 %vd(vdd vss) %v[q qbar] %v[input1 input2 null] gate
.model gate rail_powered_gate(operation=0 source_resistance=10
+ sink_resistance=30 impedance_multiplier=2 rise_time=1u fall_time=2u
+ rise_delay=500n fall_delay=800n cap_upper=2n cap_lower=3n
+ minimum_supply=3 off_upper_scale=0.1 off_lower_scale=5
+ damping_scale=1 timetol=1p)
```

The supply pair is ordered upper/lower. Both output slots are always present
in the vector; a literal `null` omits that electrical port, whereas `0`
connects it to the reference node. The same distinction applies to the
input vector (at most 64 slots); absent inputs do not participate in the
Boolean reduction. Operations 0, 1, 2 and 3 select AND, OR, odd parity and
exactly-one, respectively. Exactly-one differs from parity for three or
more asserted inputs. No artificial analog input loading is introduced.

The threshold defaults to the supply midpoint; `threshold_offset` binds a
voltage relative to the lower rail instead. Input high requires a strict
greater-than comparison. A supply span below `minimum_supply` selects the
finite off network. The producer resolves source-specific default/alias
rules and supplies explicit physical parameters. Optional Boolean `ic`
selects the bias output state; transient input evaluation is live thereafter.
A zero or omitted `timetol` selects the native default event tolerance; a
positive value explicitly controls threshold localization.

The output network uses the shared mixed-signal rail-divider material
for two independent current paths. Its unloaded phase evolves at the
full-scale directional slew rate; the complementary port uses the same
phase reflected about its midpoint. Interrupted ramps preserve their
current fraction. Propagation is inertial, not transport. Under-voltage
removes the live drive and recovery restarts the rising state from zero.
Off conductances are the configured gmin times the two off scales.
Rail capacitors remain connected even while off; the deterministic
damping conductance is capacitance times damping scale times gmin.
Their charge/current histories use the ordinary scalar companion
integrator, with one independent pair per nondegenerate capacitor.
Electrical aliases collapse matrix incidence, not source identity.

AC freezes the converged output state and includes the physical rail
conductance and capacitance matrix. The two physical branches contribute
independent thermal current noise; the numerical capacitor damping does
not. There is no ideal hidden voltage-source output or independent rail
current approximation. State transitions derive solely from the accepted
receiver/ramp history and are discarded with a rejected trial.

The native tests replay 213 independent forced DC rows, 64 complex AC
terminal columns, 84 output-referred noise measurements and the defined
input-referred measurements, 184 phase samples, and 2,373 measured
transition-current pairs at their original timestamps. They additionally
exercise bidirectional DC sweeps, hierarchical omitted ports, shared rail
aliases and four-capacitor history publication/rollback.

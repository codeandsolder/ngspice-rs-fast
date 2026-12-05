# Device-local physical Taylor equations

A physical Taylor kernel assembles the coefficients of the original
(F(x,t)+dQ(x,t)/dt=0) equations and the local state Jacobian series
of both (F) and (Q), in the finalized MNA coordinates. This is not
the Taylor expansion of a discretized companion, a limited Newton
iterate, or a small-signal AC approximation.

For a scalar junction law (y=f(v)), the value and gradient jets
are related by the analytic identity
(dy/d\tau=f'(v)dv/d\tau). Anchor the constant coefficient with the
stable scalar constitutive law and integrate the coefficient
convolution. Use the same analytic derivative for the Jacobian.
Scaled exponentials may be seeded from an already representable
scaled scalar value rather than computing an overflowing intermediate
exponential. The normalized time coordinate is chosen by the analysis;
device kernels do not assume a particular timestep.

Two-terminal current and charge use the same incidence signs and
gradient column signs. Aliased terminals cancel before stamping.
For a one-sided branch, select the branch from the voltage jet's
first nonzero coefficient at the boundary, not from an arbitrary
voltage epsilon. Explicit time/event localization remains a separate
analysis concern.

## Shared normalized coefficient arithmetic

Native and prepared physical germs use
`model_kernel_api::taylor::coefficients`. The common functions take
borrowed active input slices and a caller-owned output slice; missing
degrees are zero, while explicit zero coefficients participate in IEEE
arithmetic. Output length selects the truncation order. Multiplication,
formal division, fused multiply-add, chain-rule integration, exponential,
square root, hyperbolic tangent and right-hand comparison share these
recurrences. Native jets retain requested-order inline or pooled coefficient storage
and sparse local partial ownership; a separate active prefix identifies absent padding from
known constants and finite polynomials, without trimming explicit input
zeros. MNA scatter and history still see the full requested order. The
prepared kernel retains bounded stack storage.
No fixed-size conversion is necessary at the arithmetic boundary.

Native operations retain the maximum requested operand order, including
fused addends and the slope of a chain-rule integration. Every present
partial is evaluated at the same requested output order, not computed at
an earlier truncation order and padded afterward. Unary operations retain
their input order. Singular quotients and nonregular
square roots are errors; nonfinite coefficients are rejected at the
evaluation boundary. Saturated tangent derivatives are anchored from the
shared stable slope rather than from the rounded tangent. This also applies
to the coefficient-zero behavioral Jacobian. Device-specific composition,
implicit roots, guard recording and MNA history remain solver concerns.

## Physical evaluation workspaces

The prepared analysis owns the reusable physical workspace. Jets of
order zero through three store coefficients inline; wider jets lease
order-sized buffers from its coefficient pool. The pool retains at most
64 MiB of coefficient payload and free-list entry budget, independently of
the existing active-order and live-coefficient ceilings. The free list is
checked out for an evaluation scope, so temporary coefficients do not take a
mutex for every operation. Nested scopes restore the original owner, and
guards that escape a scope can return their storage when the list is idle.
There is no shared process-wide coefficient cache. Nonphysical standalone
jet operations do not require a physical workspace.

Behavioral forward values, reverse adjoints, active slots and gradient
storage are scratch shared across device programs. Slot identity remains
that of the compiled plan. Evaluation initializes the current program's
active slots and follows only executed branches, including after a failed
evaluation or an order change.

The workspace caches immutable physical preparation by exact model-context
dependencies, transient timing and continuation conductance; an evaluator
retains its own immutable preparation if the key changes. Scalar loading
allocates its numerical scratch only when requested, while preserving the
state-history revision captured at construction. Disposable Taylor points
are independently owned. Returning a point makes its residual, charge,
Jacobian, forcing, rate and local-history capacity available for later
trials. A live returned point is never reused by a subsequent evaluation.
Decreasing the requested order parks surplus degree buffers; growing it
reuses them. Left-sided assembly reverses odd-degree sparse contributions
in place and preserves their ordering.

The derivative-array solver likewise retains the main, tangent and selected
sparse matrix arenas, row residuals and classifications, Newton RHS and
rank-reduction scratch. Every reduction recomputes scales, row ordering,
pivots and rounding bounds; no numerical rank or factorization is assumed
unchanged merely because the sparsity pattern is unchanged.

Opt-in release benchmarks are
`physical_taylor_workspace_bench` (orders 2, 16 and 64, mixed nonlinear
and behavioral devices, both directions) and
`physical_derivative_array_workspace_bench` (coupled nonlinear storage
and derivative constraints). Run the ignored tests with
`--ignored --nocapture --test-threads=1`; compare the printed numerical
fingerprints and measure the same executable under DHAT for total blocks,
allocated bytes and peak live bytes. Changing-order, held-point and
failed-branch regression tests are ordinary tests rather than benchmarks.

## Local storage versus global MNA charge

A global MNA charge row is the **sum** of signed charges contributed
by devices at that row. It cannot identify the charge retained in
one device's own integration history. In particular, parallel
junctions, capacitors, and multi-terminal transistor charge partitions
must not each be assigned that sum.

Devices declare each local charge/charge-rate history pair together with
an optional electrical node incidence and signed scale. Thermal and internal
storage pairs have no electrical displacement-current incidence. The prepared circuit
binds them to distinct absolute slot pairs.
A Taylor evaluation records the device-local charge jet and its
sparse state-gradient jets in addition to its global MNA stamps.
Each declared pair must be present exactly once; invalid ranges,
overlaps, nonfinite coefficients and excessive coefficient counts
are errors. Left-limit reversal applies equally to local charge
and gradient jets.

At UIC, junction charges from the initial load are optional seeds
rather than prescribed capacitor ICs; a source may determine their
values instead. In ordinary initialization and at source events,
the actual accepted local charge is a physical continuity constraint.
During a transient trial, each local storage pair supplies its own
numerical companion constraint, selected by the same projected-rank
logic as independent capacitor/inductor storage. Redundant numerical
constraints are not imposed on an already determined trajectory.
The verified right-limit charge and rate replace the corresponding
candidate history slots, so the trial's temporary companion
linearization does not define accepted physical history.

## Constitutive-region events and observations

The final converged physical Taylor evaluation records executed branch
choices for native diode, level-1 JFET and Gummel-Poon BJT kernels using
the same branch trace as behavioural expressions. Device ordinals and
stable device-local slots identify the exact comparisons. The comparison
uses the one-sided jet at its actual bias, with a binary region for each
strict constitutive decision. Trace only active laws: absent saturation
currents or depletion capacitances, inactive channel direction, and
numerical approximation switches do not generate physical guards.

The common event engine uses predicted roots only as probe hints,
localizes observed changes against disposable solves of the original
accepted state, and verifies the right limit before publishing history.
The diode guards cover reverse continuation, breakdown, recombination,
depletion and high injection; the JFET guards cover channel direction,
cutoff, linear/saturation, and gate junctions; the BJT guards cover
junction and depletion continuations, diffusion activation, base-charge
root and base-spreading resistance clamp. A jump in an unconstrained
static current need not be a charge impulse. Conversely, a discontinuity
in a constrained storage coordinate must not be hidden by choosing
another scalar branch or restarting integration.

Selected nonlinear-device terminal observations are accumulated directly
from the same solved physical Taylor residual and charge-rate coefficients.
Left-limit coefficients are converted using their signed time scale.
Only the device's external electrical rows are collected: internal
series nodes already satisfy KCL. Ground is the negative sum of distinct
external rows. The optional snapshot travels with the disposable trial
and is published only on acceptance; rejected trials cannot modify the
accepted observation. The accepted charge/rate and normalized device
state slots likewise come from the selected germ rather than a scalar
reload at an isolated equality.

For devices without a Taylor observation snapshot, the instantaneous
observation path retains its existing device-local physical current
accessors or reconstructs displacement current from the accepted local
charge-rate histories. Neither path assigns a shared MNA charge sum to
individual devices.

## Prepared compact-model artifacts

The prepared-device Taylor adapter consumes the accepted producer ABI
through the same scalar preparation or typed tile lane as ordinary loads.
It gathers coefficient-major local coordinates from the finalized MNA
state, supplies zero for ground, and adds circuit ambient Kelvin only to
the constant coefficient of thermal coordinates. It does not apply
Newton limiting or compute a second model preparation.

The adapter scatters current, charge and their Jacobian coefficients to
the original bound rows and columns. Local storage gradients combine
aliased columns before becoming history constraints. Computed charge
has one local history pair per descriptor equation, including grounded,
thermal and internal equations; only electrical pairs contribute to
terminal displacement-current observations. Exact trial coordinates and
their exactness marker are retained with the germ, so a fully covered
canonical trial requires no scalar reload.

Executed producer guard sites and their polynomial surfaces are passed
directly to the shared branch trace. The analysis retains responsibility
for reversing left-limit coefficients, event localization and publishing
accepted history. Unsupported Taylor capabilities and orders return an
explicit error rather than falling back to scalar or small-signal loads.

The qualification suite covers direct producer coefficient comparisons,
candidate A/B/A ownership, aliased terminals, thermal offsets, recovery
storage and diode depletion-region crossings. These tests are distinct
from the ordinary prepared-device DC/AC verification.

## Native diode

The diode physical kernel covers the temperature-adjusted bottom
and sidewall characteristics, cubic reverse continuation, breakdown,
recombination, tunnelling and high-injection knees; depletion and
equilibrium diffusion charges; the actual series-resistance topology;
and the separately retained conservative diffusion-recovery coordinate
when VP activates it. The recombination gradient follows the physical
Newton law rather than the distinct C-compatible small-signal
conductance.

The charge slot retains depletion plus diffusion charge when recovery
is inactive. With recovery active it retains depletion alone; the
additional slot retains physical recovery charge (q=x/qpscale).
The separate state equation and terminal recovery-current coefficient
are identical to the ordinary conservative charge-state contract.

This architecture does not by itself port every transistor family, arbitrary
history-dependent or discrete device models. Other device families
must provide their own exact kernels and local storage contracts.

## Level-1 JFET

The normal and inverse Sydney channel polynomials and their analytic gate
and drain partials are expanded on the active one-sided germ. Gate
junction current and depletion charge reuse the native diode Taylor
laws, with the JFET's temperature-adjusted emission and grading.
Source/drain series conductances retain their physical prime-node
coordinates. The two local charge/rate pairs retain the normalized
per-unit-multiplicity charge expected by the ordinary JFET load; global
MNA charge includes polarity and multiplicity. This distinction matters
for P-channel devices and parallel instances. No finite differences or
AC-to-transient approximations are used.

## Gummel-Poon level-1 BJT

The multivariate local differential jet carries sparse partials with respect
to normalized BE, BC, BX, substrate, and external-base/prime-base voltages.
The same Taylor arithmetic supplies each current or charge and all of its
partial series; only absolute sparse MNA derivatives are stamped. BE
diffusion includes the Early/high-injection base charge and its BC-dependent
transit-time multiplier. The four physical charge-history pairs stay
separate. Base spreading resistance is differentiated through its
bias dependence, not frozen as in the ordinary C Newton load. On the
substrate exponential clamp the physical derivative is the derivative of
the clamped current, not the C load's retained exponential slope.

## Conservative BSIM4

The scalar current and charge laws and physical differential jets share
constitutive arithmetic, including channel orientation, depletion, overlap,
velocity saturation, mobility, substrate current, gate tunnelling
and GIDL/GISL. The ordinary reference Newton and AC stamp conventions remain
separate from the physical derivative of the actual value law. In particular,
a clamped scalar value may have a different reference Newton partial than
its physical derivative.

BSIM4 capMod 0–2 are the conservative charge modes implemented here.
Their local histories retain the normalized QB, QG, and
QD charge/rate pairs at bulk, gate, and drain prime relative to source prime.
BSIM4 also retains QGMID for distributed gate resistance and QBS/QBD for
split body resistance. In the split case QD includes the drain-side depletion
charge with its terminal sign; the independent body histories add the
corresponding charge on the body sides. Raw source/drain junction and overlap
incidences do not reverse with channel orientation. Current/charge scales
include polarity and multiplicity, including the BSIM4 per-instance
multipliers; finger scaling belongs to the underlying model laws.

Bias-dependent piecewise laws observe comparisons of the active one-sided
germ, not just its constant coefficient. Constitutive guards retain the
compiled comparison site, enclosing lexical invocation path, and structural
operand ordinals. Inactive helper invocations cannot renumber another
physical comparison. Duplicate identities are reported as a kernel error.
Numerical rearrangements of the same analytic law do not emit physical
branch events. The shared differential arithmetic carries the exact
state-gradient jets alongside the values.
The scalar reference load uses stack-local first derivatives, with no
Taylor-series allocation. Junction geometry, active tunnelling regions,
depletion continuations and bias-independent transport coefficients are
bound once in the temperature/instance setup. Model-constant operands
avoid redundant tangent terms, and the shared effective-drain root
evaluates only the outputs its consumer requires. The scalar host resolves
local MNA rows once per load and submits ordered, bounded sparse batches;
trace divergence resumes coordinate-checked stamping, with every original
contribution and column peak retained. Bias selection binds the immutable
mode and source potential once and only reads the limiting history when
required. Inactive charge companions carry their exact zero contributions
and NQS equilibrium partition directly, after the DC-sweep charge-state
updates where required. The companion records whether its charge-deficit
partition terms are present; absent terms need no product reduction, while
active terms and nonfinite charge-deficit products retain the ordered law.
Trial state initialization and writeback use bounded bulk access with the
same per-slot history precedence and first-error semantics. Cancellation-
sensitive residuals use exact integer alignment when the actual significands
fit, and the full exact accumulator otherwise. Both round directly at the
final binary64 precision, including subnormal midpoints; value-only sums
avoid decomposing multiplication by one. The separately scaled complex
arithmetic retains its exponent-bearing intermediate. The instantaneous physical load uses order-zero
differential arithmetic and independent storage constraints; the verified
trajectory supplies accepted local charge rates. BSIM4's frequency-specific AC
reassembly does not imply time-domain memory. The transient NQS selector
instead adds an absolute charge-deficit coordinate (not a voltage relative
to source prime). With normalized deficit charge `q_dump = 1e-9 * q_def`,
equilibrium channel charge `q_eq = -(q_gate + q_bulk)`, and relaxation
`r = g_crg * q_dump / CoxWL`, the hidden equation is
`r + d(q_dump - q_eq)/dt = 0`. Its equation scale is polarity times instance
multiplicity. Drain and source receive the orientation-aware partitions of
the relaxation current and the gate receives their negative sum, scaled
by the terminal charge multiplier. Intrinsic quasi-static terminal charge
is replaced by this coupling; junction and overlap storage remains.
The signed difference is the independent non-electrical physical storage
pair; equilibrium and deficit observations retain their separate reference
companion value/rate pairs without imposing two continuity constraints on
one channel state. The low-charge partition comparisons use the same
guarded threshold as the scalar companion; AC NQS selection remains
independent.

BSIM3 v3.3 uses the prepared physical producer for all four quasi-static
charge modes and the exact augmented NQS equations. The native v3.2 setup
and scalar circuit capabilities remain distinct from that Taylor admission.
Do not reintroduce a solver-local copy of those constitutive laws.

## Boundary of memoryless storage

A device's AC capacitance is not sufficient to specify its physical charge.
In the classic MOS Meyer model, gate-source capacitance depends on both
junction voltages while the branch charge increment uses only the
source-junction voltage change. A voltage-only gate-source charge would
therefore require incompatible mixed partials in the general case. MESFET
and JFET2 partition a Statz gate charge increment using both the current
and accepted junction voltages; JFET2 additionally retains delayed gate
voltages and averaged power. HFET incremental charge updates likewise
retain accepted charge and voltage. These models cannot in general be
converted to memoryless F/Q kernels by integrating the AC capacitance at
one bias or freezing a previous state.

### Non-exact differential storage and classic MOS levels 1, 2, 3, 6, 9

The derivative-array residual is now `F + dQ/dt + R(x, dx/dt, t)`.
For a branch one-form `R = C(x,t) dv/dt`, the local differential jet
supplies the state partial `(dC/dx) dv/dt` and the independent velocity
partial `C dv/dx`. The array convolves both partial series; the velocity
term carries the differentiated coefficient's degree divided by the time
scale. The highest available state degree supplies the final rate
coefficient without extrapolation.

Each active branch declares its accumulated charge/rate and driving
voltage/rate pairs independently. At accepted steps the solver inverts
its actual integration corrector for the accumulated charge, preserving
the integration constant. A zero-duration event retains that charge and
requires continuity of the driving voltage; it does not invent a path
through a discontinuous bias change. Structurally absent capacitances
impose no rate-history constraint. Canonical slots are bound and validated
against the declared drive, without overlapping another storage pair.

MOS1, MOS2, MOS3, MOS6 and MOS9 supply normal/inverse channel and Meyer capacitance equations
through common scalar and differential arithmetic, with physical junction
charge and separate Meyer rates. The ordinary C-compatible companion
remains unchanged; the physical derivative-array path uses the new law.
Qualification includes a closed bias loop with analytically nonzero
accumulated charge, both polarities and trapezoidal/Gear integration, and
independent higher-order rate and Jacobian witnesses.

With no oxide capacitance, the MOS1/MOS6 gate overlaps are instead exact
linear charges, with no rate-history slots or artificial drive constraints.
MOS3/MOS9 share their channel value equations and preserve the original C
scalar Jacobian while differentiating the physical value laws themselves.
MOS6 handles analytic cutoff germs without differentiating an irrelevant
fractional-power saturation voltage.

MOS2 follows the same scalar Grove–Frohman and Baum value equations. The
physical path continues a simple selected quartic root implicitly, with
formal Newton coefficient doubling and the exact local partial law
`-P_parameter/P_root`. Root positivity and the quartic discriminant mark
algebraic branch boundaries; numerical solver choices are not physical
branches. A root not resolved to floating-point accuracy or an unresolved
multiple root is an explicit numerical error. Derived channel shortening
uses the regular product `lambda*VDS` at zero drain bias; the ordinary C
load retains its historical small-voltage Newton branch and Jacobian.

MESFET level 1 supplies the two Statz one-forms `Q_gs' = C_gs(vgs,vgd)*vgs'`
and `Q_gd' = C_gd(vgs,vgd)*vgd'`, using the actual first partials of the
shared total-charge equation. The separate accumulated offsets are preserved;
their sum evolves by the exact differential of total charge even though each
branch generally has a nonzero closed-loop integral. Both histories have
fixed drive slots; only active storage participates in the physical DAE.
An absent depletion term does not evaluate its otherwise irrelevant square
root. The ordinary incremental companion retains its reference update rule.

HFET2 uses the common HFET1/2 scalar and differential carrier-density,
transport and capacitance equations with independent gate-charge one-forms.
The ordinary reference load keeps its Newton partials. In particular,
HFET2 uses the original gate-source bias after taking the absolute drain
voltage, reverses channel current and exchanges gate capacitances in inverse
mode. The physical Jacobian differentiates that signed value law, including
the actual exponential leakage derivative, not the reference Newton sign
convention. The two accumulated history offsets are seeded as `C(v)*v`
at transient startup and advanced independently thereafter. Carrier-density
cutoff and zero-smoothing branches retain their one-sided limits.

MESA levels 2–4 bind the two independent charge rates to the prime-prime
voltage differences; the capacitance coefficients depend on the prime-node
biases and the absolute source-voltage threshold correction. Shared scalar
and differential transport retains the original level-specific Newton and
spectral conventions, whereas the physical residual differentiates the
actual signed channel and gate currents, including the AG correction.
The stored offsets start at `C(v)*Vpp` and are advanced independently.
Nonanalytic fractional powers at zero drain bias cannot supply arbitrary
Taylor order. The empirical frequency-dependent lambda blend has no
time-domain physical law and remains explicitly unsupported here.

JFET2 shares its Parker–Skellern total-charge and channel laws with the
ordinary load. The Statz partition evolves through separate gate rates
and the drain-source capacitance is an exact charge. With nonzero
`TAUG`, the sorted high and low junction voltages drive independent
first-order relaxation states; with nonzero `TAUD`, the unreduced
channel power drives its own state. The continuous equations are
`tau * z' + z - input = 0`; at zero time constant the corresponding
state is algebraically eliminated. A drain reversal changes the sorted
drives, not the identities of the stored filter states. Their rows are
allocated only in the physical derivative array, leaving the ordinary
MNA topology and finite-step reference filter recurrence unchanged.
Accepted histories and the state rates seed each new derivative array;
source events constrain the independent state values rather than resetting
them to their instantaneous inputs. A JFET2 with no gate storage or
delayed states is memoryless, including its exact drain-source charge.

HFET1 uses the same transport and capacitance laws as HFET2, and shares
its own two-exponential gate leakage, thermionic gate current and
`A1`/`A2` channel corrections between scalar and differential evaluation.
The removable common zero of the leakage approximation is evaluated
by analytic local series division rather than a finite difference.
HFET1's gate rates use the prime-prime voltage drives, which may be
distinct from the channel's prime-node controls. Its drain-source charge
is exact and coexists with these non-exact rates.

For these families, the physical derivative formulation keeps the independent
accumulated charge offsets and delayed states, evaluating their rates and
partial derivatives without differentiating an integrated companion.
Memoryless evaluation refuses non-exact rate laws or independent delayed
states. The ordinary transient load retains its C-compatible recurrence.
These rules qualify the path-dependent storage work of
[#253](https://github.com/codeandsolder/ngspice-rs-fast/issues/253).

Prepared compact models must expose the same exact Taylor equations at the
producer-owned kernel boundary. Scalar residual and Jacobian values do
not determine higher derivatives. The ABI work is tracked in
[preprocess #79](https://github.com/codeandsolder/ngspice-rs-preprocess/issues/79).

Continuous switch and prepared PWL-resistor branch laws are tracked in
[#257](https://github.com/codeandsolder/ngspice-rs-fast/issues/257).
That is a separate implementation and qualification obligation, not
a claim that the current scalar models support high-index derivatives.

## Native BSIM3 v3.3 binding

Native BSIM3 and prepared HSPICE BSIM3 reuse the common prepared Taylor bridge rather than defining a circuit-side compact model. The checked projection owns descriptor capability admission, coefficient-major workspace shape, local-to-global row and column binding, alias accumulation, physical history gradients, and executed guard forwarding. The caller selects the coordinate convention: thermal absolute-temperature offset and, for BSIM3, the intrinsic electrical source reference. The latter is subtracted from electrical coordinates only, leaving internal charge-deficit coordinates unchanged. Both prepared scalar and tile evaluation use the same projection. The row-history mapping selects intrinsic QB, QG, QD and (for transient NQS) QSTATE; normalized history is physical Q divided by signed instance multiplicity. Physical current and charge stamps themselves are not normalized again. The electrical histories use the intrinsic source as the negative incidence, while the actual hidden deficit row is constitutive and has no terminal incidence. The existing series primes are ordinary electrical coordinates. The ACNQSMOD-only selector uses the same quasi-static time storage; it opts in to the physical time law without changing frequency-domain admission. Each producer guard is forwarded to the existing branch-event machinery. Scalar observation refresh only fills non-integrated candidate metadata, never overwriting the authoritative germ charge/rate pairs.

The conservative qualification compares F/Q/G/C jets against independent scalar samples on smooth constitutive regions, including both signs of intrinsic body bias in externally tied bulk/source layouts with series resistance. Coupled ramp and reversal circuits exercise both polarities and Gear/trapezoidal integration for BSIM3 CAPMOD 0–3 and BSIM4 CAPMOD 0–2. The reversal witness checks instantaneous physical current at every accepted point and independent one-sided charge differences on the same physical branch, with samples on both sides of the reversal. BSIM3 stencil selection uses the actual executed producer guard identities, including the CAPMOD=1 saturation threshold near zero drain bias. Signed zero follows the physical comparison predicate, not a sign-bit test. A Taylor polynomial is never a continuation across a constitutive branch change.

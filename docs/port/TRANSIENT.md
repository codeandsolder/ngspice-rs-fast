# SPICE-compatible companion transient driver (#26)

Ordinary `.tran tstep tstop [tstart [tmax]]` runs the adaptive trapezoidal /
Gear-2 **companion-model** driver, `analysis::companion_transient`
(`src/analysis/companion.rs`), the only transient backend; the diffsol BDF
backend was removed in M10 wave 0.5 ([NATIVE_SOLVER.md](NATIVE_SOLVER.md)).
C references (read-only behaviour): `dctran.c`, `ckttrunc.c`, `cktterr.c`,
`niinteg.c`, `nicomcof.c`, `traninit.c`, `captrunc.c`, `indtrunc.c`.

## Selecting the backend and method

| Request | Result |
| --- | --- |
| no `backend=` (or `backend=companion`) | companion driver, trapezoidal rule |
| `method=trap` / `trapezoidal` | trapezoidal (order 2, backward Euler at startup and after breakpoints) |
| `method=gear` | Gear order 2 (same order policy) |
| `maxord=1` | backward Euler throughout (C: `CKTmaxOrder > 1` is required to raise the order) |
| `maxord=2..6` (gear or trap) | identical runs: `dctran.c` only raises the order from 1 to 2, see [Gear `maxord` 3–6](#gear-maxord-36-98) |
| `maxord=0`, `7` and above, non-integer | explicit `Unsupported` error (C clamps to `1..=6` with a warning) |
| `backend=companion` | the same driver |
| `backend=diffsol` (with any method or options) | explicit `Unsupported` error from the `.tran` dispatcher (`src/analysis/transient.rs`): the BDF backend was removed |
| `method=bdf`, unknown backend/method, unknown or duplicate options | explicit errors |
| `uic`, `.ic`, `.nodeset`, instance `ic=` on the companion driver | implemented for linear and nonlinear circuits, see [Initial conditions](#initial-conditions-27) and [Nonlinear initial conditions](#nonlinear-initial-conditions-99) |

`.option method=`, `maxord=`, `reltol=`, `vntol=`, `abstol=`, `chgtol=` and
`trtol=` are forwarded by `RunConfig::request_for` as the request arguments
`method=`, `maxord=`, `rtol=`, `vntol=`, `abstol=`, `chgtol=`, `trtol=` unless
the request already states them (explicit request > deck > defaults).
The caller's typed `TransientWorkBudget` is independent of the source
analysis, solver tolerances and sampling. A `RunConfig` or `PreparedAnalysisPlan`
accepts it with `with_transient_work_budget`; `simulate` and `simulate-bundle`
accept `--transient-work-budget N`. The native literal request option
`maxsteps=N` is also an execution ceiling; when both are specified the
smaller wins. With neither, the ceiling is 1,000,000. Positive machine-sized
integers are accepted without a separate arbitrary upper limit. It does not
allocate storage proportional to the ceiling.

Each initial candidate, derivative initialization, integration attempt,
restart midpoint, branch-localization probe and independent right-limit
solve charges a work unit before execution; Newton iteration limits remain
independent. `TransientStats::work_units` reports the exact charged count.
PSS uses the same ceiling for its complete sequence of transient maps,
including stabilization, probes and final emission, rather than resetting it
for each map. A prepared bundle applies the ceiling separately to every
independent analysis candidate. A conservative nominal lower bound on work
from time zero (using the largest integration ceiling and representable
clock slack) rejects provably impossible requests before solving. It is not
a prediction of adaptive cost; the runtime counter remains authoritative.
`.option itl4` bounds the Newton iterations of each nonlinear trial: C's
nominal `CKTtranMaxIter` default is 10, but `NIiter()` (`niiter.c`) raises any
limit below 100 to 100, so the effective default is 100 and the deck value is
forwarded as request `tranmaxiter=max(itl4, 100)` (the request key itself is a
literal `1..=10000` port knob),
`.option xmu` (request `xmu=`, `0..=0.5`, default 0.5) is the trapezoidal
weighting of `nicomcof.c`, and `itl1`/`itl2`/`srcsteps`/`gminsteps`/`gminfactor`
(requests `maxiter=`, `stagemaxiter=` etc.) configure the nonlinear initial bias (#110).

Defaults are ngspice's: `reltol` 1e-3, `vntol` 1e-6 V, `abstol` 1e-12 A,
`chgtol` 1e-14 C and `trtol` 7. The independent work ceiling is described above.

## Algorithm

Per trial the driver loads every device into a fresh matrix, right-hand side and
`TrialState` (`Circuit::load`), solves, and then either **rejects** (the trial is
dropped; neither `StateHistory` nor `StepHistory` nor any device changes) or
**accepts** through `Circuit::accept_point` (accept hooks first, history commit
last, atomic) followed by `StepHistory::accept`. An accept-hook failure aborts
the run with an error; no partial plot is returned.

* **Initial point.** Without `uic`: `A x = b(0-)`, the DC operating point with
  the sources at their left limit at `t = 0` (C evaluates the waveform in
  `MODETRANOP`), with `.ic` node
  voltages imposed (below). With `uic`: no solve, see below. The charge/flux
  state, with zero derivative, fills the whole accepted history (C copies
  `CKTstate0` into `CKTstate1..3`). Floating capacitor nodes or ideal-source
  loops have no DC point and fail unless an `.ic` fixes the floating node.
* **Step sizes** (`traninit.c`, `dctran.c`). `maxstep = tmax` if given, else
  `min(tstep, (tstop - tstart)/50)`; `delmin = 1e-11 maxstep`; first step
  `min(tstop/100, tstep)/10`, cut at the `t = 0` breakpoint to
  `0.1 min(tstop/50, gap to next breakpoint)` and divided by ten (the
  XSPICE build of `dctran.c`, which the reference binary is, has no
  `2 delmin` floor there). `tstep` limits the step; it is not an output
  spacing. The driver is a literal port of the `dctran.c` loop (XSPICE
  branches, no event-driven instances): `CKTtime += CKTdelta` per trial and
  `CKTtime -= CKTdelta` on rejection (never a restored or assigned time),
  `CKTsaveDelta`, `CKTbreak`, `firsttime`, the end test
  `AlmostEqualUlps(CKTtime, CKTfinalTime, 100)`, and each trial's Newton
  solve starting from the previous trial's last iterate (`CKTrhsOld`, also
  after a rejected or non-converged trial), so accepted time points are
  bit-identical to ngspice whenever the device loads are.
* **Truncation error** (`CKTterr`, via `Coefficients::truncation_timestep`) for
  every device with `Device::truncation_slot()` (capacitors, inductors) from
  divided differences of the charge/flux over the trial and accepted points,
  with `reltol`, `abstol` (on the charge/flux derivative), `chgtol`, `trtol`.
  The next step is `min(2 dt, bound)`. A trial with a bound of at most `0.9 dt`
  is rejected and retried with the bound; the first step is never checked.
  Optional `newtrunc` adds a voltage predictor/corrector bound with
  `ltereltol`, `lteabstol`, `ltetrtol` (defaults 1e-3, 1e-6 V, 500).
  Unlike C's optional predictor build it retains the charge/flux and event
  bounds, and resets predictor history at physical breakpoints. Only real
  voltage coordinates participate; current and private constitutive
  coordinates do not. These options resolve per transient, and request
  `newtrunc=0` disables the deck flag. No predictor state is kept when off.
  The voltage history is a bounded ring of seven values per bound physical
  row, reused across accepted points and breakpoint epochs. It does not
  copy the full MNA vector. Predictor geometry (including the original
  rounded Neville ratios with separated exponents) is prepared once per
  LTE estimate, not per voltage coordinate (#304).
  Charge LTE binds accepted vectors, tolerance validation and error
  constants once per estimate. Each slot still validates its samples and
  divided differences; every nonfinite ratio is rejected before reduction.
  Order 1 reduces the individual bounds directly; order 2 reduces finite
  nonnegative pre-root ratios and takes one correctly rounded square root.
  Higher-order libm roots retain the per-slot sequence. Discrete and delay
  bounds are unchanged.
  Devices without charge storage add their own bound through
  `DeviceTimestepControl::timestep_limit` (S switches: `swtrunc.c`, see
  [SWITCHES.md](SWITCHES.md#timestep-control)).
* **Order policy.** Order 1 (backward Euler) for the first step and the first
  step after every breakpoint; after an accepted order-1 step the order-2
  estimate is probed and order 2 is kept if it allows more than `1.05 dt`
  (C overwrites the step with the probe either way); no order above 2 is ever
  probed, whatever `maxord` allows. Like C, the probe on the
  second step uses `maxstep` placeholders for the not-yet-existing older steps
  (`StepHistory::with_fill`). Non-convergence of a nonlinear trial divides the
  step by eight and returns to order 1.
* **Breakpoints.** C's table `CKTbreaks` (`devices::BreakTable`, starting as
  `{0, tstop}`, `CKTsetBreak`/`CKTclrBreak` merge rules with `CKTminBreak =
  10 delmin` by default in XSPICE builds; `minbreak=` overrides this distance in seconds, not the minimum timestep, and zero restores the default) is filled at every accepted point by the
  sources' accept hooks (`devices::SourceBreaks`, `VSRCaccept`/`ISRCaccept`):
  a voltage PULSE or any PWL requests its *next* corner after
  `time + CKTminBreak`, computed from the accepted time in C's operation
  order; a current PULSE keeps ISRC's older `CKTbreak`/`SAMETIME` scheme;
  SIN/EXP/SFFM/AM request none. Devices add entries through the same
  `CKTsetBreak` rules when they accept a point (transmission lines, see
  [Device-driven breakpoints](#device-driven-breakpoints-and-delay-history-adr-84)).
  The pending table stores up to 32 entries inline, with bounded scans
  and shifts. Larger tables promote once to an ordered index with
  logarithmic predecessor/successor lookup and front removal. An indexed
  update retains the search cursor through insertion, coalescing and
  successor replacement; a timestep reads the front once between mutations.
  See [the breakpoint and arrival performance record](performance-baselines/2026-11-28-breakpoint-arrivals.md).
  A successor within the merge distance takes
  priority over a predecessor, including an equal predecessor; duplicate
  entries retain insertion order and the original signed-zero bits. The
  two-entry clear appends the final-time sentinel even when an already
  queued event lies beyond it: two ascending runs preserve the resulting
  sequence. Diagnostic iteration borrows this sequence without allocating
  a snapshot. Construction rejects non-finite or negative final times
  and merge distances. The accept-time source scheduler now binds only
  event-capable sources once to the immutable, resolved LinearSystem (#136),
  retaining their original indices and two C-compatible type phases.
  Constants and continuous-function sources are excluded from every
  accept-point traversal; voltage PULSE/PWL and current PWL are checked at
  every accepted time, while a current PULSE is checked only when CKTbreak
  is set. Unknown waveform defaults remain checked, preserving the original
  error rather than being treated as inert. A new scheduler is required
  for another effective system; resetting the same bound schedule only
  restores its per-source C break-time state. Source corner arithmetic,
  merge priority, delay-device interleaving and accepted event grids are
  unchanged.

  The opt-in Acer #136 source-enumeration benchmark uses 2,000 accepted
  points, both current and voltage phases, and two active Step sources
  among 1,000/10,000/100,000 inert constants. Its full-scan reference
  uses the identical Request physics kernel and compares every
  BreakTable bit:

  | Total sources | Old scanned visits | Bound visits | Old scan | Bound |
  | --- | ---: | ---: | ---: | ---: |
  | 1,002 | 4,000,000 | 4,000 | 14.28 ms | 45.40 µs |
  | 10,002 | 40,000,000 | 4,000 | 134.50 ms | 45.57 µs |
  | 100,002 | 400,000,000 | 4,000 | 5,059.97 ms | 45.97 µs |

  Source requests and breakpoint bits match the old full scan.
  These are source-enumeration times in the debug test binary under
  concurrent host load, not entire transient-solver times.
  In the opt-in release breakpoint benchmark on Acer, three trials each
  at 4096, 16384 and 65536 distinct events in ascending and shuffled order
  used 9.09 s of CPU time with the former vector and 0.37 s with the index;
  peak process RSS was 3640 and 9664 KiB respectively. Median elapsed
  insertion/draining times (ms), under concurrent build load:

  | Order | Events | Insert, vector → index | Drain, vector → index |
  | --- | ---: | ---: | ---: |
  | Ascending | 4096 | 8.451 → 1.545 | 0.811 → 2.434 |
  | Ascending | 16384 | 193.370 → 52.555 | 32.557 → 10.674 |
  | Ascending | 65536 | 2155.333 → 114.531 | 653.328 → 19.558 |
  | Shuffled | 4096 | 3.573 → 2.697 | 0.870 → 0.410 |
  | Shuffled | 16384 | 75.649 → 26.197 | 27.349 → 5.030 |
  | Shuffled | 65536 | 1156.176 → 165.627 | 705.961 → 42.209 |

  Test-only counters on the 65536-event shuffled sequence measured
  1,074,070,895 vector lookup visits and 3,221,158,545 shifted entries
  before indexing, versus 6,865,739 tree-key comparisons (node-local
  movement is not counted). The bitwise sequence oracle passed all
  75,000 randomized transitions.

  At each step the driver clears entries at or
  within `CKTminBreak` of the current time, cuts the step to `CKTbreaks[0] -
  CKTtime` when it would pass it (the landing time is `CKTtime + CKTdelta`,
  not the breakpoint value), or halves the distance when `t + 1.9 dt` passes
  it (unless `t + dt` is the stop time). The step ending at a breakpoint
  evaluates the forcing with `Limit::Left`, others with `Limit::Right`; only
  port-only jumps (repeated-PWL boundaries, `Waveform::Step`) distinguish
  them. History is *not* cleared at a
  breakpoint (C does not); only the order resets, so the post-breakpoint
  backward-Euler step re-derives the capacitor current/inductor voltage from
  continuous charge/flux. Source stamping is part of the device load
  (`IndependentSource::stamp` with `Forcing { limit, timing }`).
* **Minimum step and limits.** At or below `delmin` after a rejection the step is
  retried once at `delmin`, then the run fails with "timestep too small"
  (`dctran.c`). All initialization, integration and localization work is bounded by the
  finite execution budget (C has no such bound).
* **Newton structure.** `load -> solve -> converged?` per trial. Linear circuits
  take one solve and then a matrix-free reload at the solution for the trial
  state (one factorization per trial). Nonlinear devices iterate up to 10 times
  with `reltol`, `vntol` on node rows and `abstol` on branch rows; nothing in the
  repository evaluates nonlinear physics yet (M4), the loop is exercised by test
  devices.

## Initial conditions (#27)

C references (all behaviour below was read from the sources and re-checked with
the reference binary): `inppas3.c`/`cktsetnp.c` (storing `.ic`/`.nodeset`),
`cktic.c` (`CKTic`), `cktload.c` (constraint stamping), `niiter.c`
(`MODETRANOP`/`MODEUIC` shortcut), `dctran.c`, `capload.c`, `capgetic.c`,
`indload.c`. Code: `src/analysis/initial.rs` and
`Driver::initialize` in `companion.rs`. Tests: `tests/initial_conditions.rs`
(analytic) and opt-in `tests/c_initial_conditions.rs` (live C).

| Item | C behaviour | This port |
| --- | --- | --- |
| duplicate `.ic`/`.nodeset` for a node | each entry overwrites the node field: last wins | same (deck order, across cards) |
| unknown node | warning "IC on non-existent node ... ignored" (any analysis) | **error** with the entry location, in every analysis and backend |
| `.ic`, no `uic` | enforced in every iteration of the `.tran` initial bias only (`cktload.c`, `MODETRANOP`, not `MODEUIC`); row replaced by `v = ic`, or by a `1e10` conductance when the row holds a branch-current entry | same: `ZeroNoncurRow` zeroes the row in place (so the sparse ordering is C's), then `v = ic`, or the `1e10` conductance and RHS when a branch-current column remains. Entries contradicting ideal sources/inductors (DC shorts) are errors, below |
| `.ic` in `.op`, `.dc`, `.ac` | ignored (`MODETRANOP` only) | accepted, ignored, nodes validated |
| `.nodeset`, no `uic` | stamped only in `MODEINITJCT`/`MODEINITFIX` iterations, then released; a convergence hint | same, linear circuits included (`.op`, `.dc`, `.ac`, transient bias): the result is the plain one up to rounding, since the forced rows change the values the first ordering sees, bit-identical to C |
| instance `ic=` (C, L), no `uic` | ignored (`capload.c`/`indload.c` use it only for `MODEUIC`) | ignored |
| `uic` | `NIiter` returns after one `CKTload`, no solve; `CKTic` copies `.nodeset` then `.ic` into the node vector; `CAPgetic` takes an unset capacitor `ic` from those node values (instance `ic=` always wins); inductor current = `ic=` else 0; no `t = 0` row is written; a breakpoint at the `.tran` step is added (`CKTsetBreak(CKTstep)`) | same, including `.nodeset` acting as a node IC and the missing `t = 0` row and the step breakpoint; the first row is the first accepted time |

**Without `uic`.** The `.ic` constraints replace the KCL rows of the constrained
nodes in `A x = b(0-)`; the result is the `t = 0` row, and the charge/flux state
is `C v`, `L i` of that point. Then the constraint is released: the run is an
ordinary transient (verified against `1 - 0.75 exp(-t/tau)`, max error
2.3e-6 V at 10 us steps, and against C at 1.6e-9 of the C tolerance bound).
Every entry is forced as `cktload.c` forces it. A row that keeps a branch-current
column (a node on a voltage source or inductor) gets C's `1e10` conductance, so
for `v1 in 0 1` with `.ic v(in)=1` the branch current at `t = 0` is C's 0 A,
not the physical current. Nodes whose voltage is already fixed by ideal voltage
sources and inductors (DC shorts) chained to ground, or to another constrained
node, are checked structurally first using a typed constraint graph. Its
numeric spanning forest and structural components share the same edge
provenance; E/H outputs connect the structural components without inventing
a voltage. Redundant voltage checks walk from the positive terminal to the
negative terminal along rooted forest links, preserving each reference
addition/subtraction and visiting only that path. Connecting two components
re-roots only the smaller component; redundant checks allocate no full-size
potential vector. Scratch is reused. A weighted union-find would change
rounding. In the opt-in `redundant_constraint_graph_benchmark` (Acer,
optimized test profile, 2026-11-22), 9,999 adjacent redundant checks on
a 10,001-vertex forest took 23.77 ms instead of 5.912 s for full DFS;
19,998 path vertices versus 99,999,999 full traversal vertices. The ordinary
rounding test compares all 8,192 ordered endpoint pairs in two insertion
orders against the previous DFS. These local identity types do not preempt
the wider MNA row API changes proposed in upstream issue #198. In particular, an `.ic` that disagrees beyond
`reltol`/`vntol`, or two entries on rigidly tied nodes, is an explicit error
instead of C's meaningless `1e10` compromise (`i(v1) = -1e10`). A node with
only capacitors (no DC point) becomes solvable through its `.ic`.

**With `uic`.** Capacitor charge is `C ic` (instance `ic=`, else the difference of
the `.nodeset`/`.ic` node values, else 0), inductor flux is `L ic` (default 0
current; positive from the first to the second terminal). `x` is only the Newton
guess; the first timepoint is solved with backward Euler from that state and
sources at their right limit at `t = 0`. C never checks consistency; this port
does, **exactly**, before any accept hook or plot row exists
(`initial::check_impulse_free`): it forms the instantaneous problem (capacitors
become voltage constraints with free current, inductors fixed currents with free
voltage, sources at the right limit) and requires a solution. Redundant but
consistent relations (a capacitor whose `ic` equals the source across it, an
inductor carrying the series current source's current) are accepted;
contradictions (capacitor across an ideal source with another `ic`, a capacitor
loop whose voltages break KVL, an inductor current against a series current
source, a step source whose right limit at `t = 0` differs from the capacitor
`ic`) are errors naming the element; anything else singular or non-square is
reported as ill-posed (a singular system may be consistent but
underdetermined, not necessarily impulsive). The reduced-system builder uses
explicit ground vertices, absolute MNA row identities, eliminated fixed
currents, and distinct reduced and compact equation/variable identities.
It preserves RHS elimination and stamp order, folds duplicates before
identifying empty equations/variables, and checks empty equations against
their original current/voltage tolerances. Contradictions report the
connecting voltage-relation path or the actual fixed-current row, including
controlled-source provenance. No tolerance or general numerical rank policy
is relaxed. Failed initialization returns before any state exists (tested with
an accept-hook probe: zero hooks called).

Divergences from C: `.ic` entries contradicting a source and impulsive `uic`
states are errors where C produces garbage or a first-step spike; unknown nodes
are errors. Consistent entries load exactly C's rows, `1e10` included.
Coupled inductors (K, #80) start from the coupled fluxes `L ic + sum(M ic_k)`;
see [MUTUAL_INDUCTANCE.md](MUTUAL_INDUCTANCE.md). Nonlinear circuits and the
`off`/`ic=` of diodes and transistors follow in the next section (#99). Not
covered: `.ic` inside subcircuits and `.nodeset all=` (`NotYetPorted` in the
parser), `.op`-only `.ic` use (C copies `.ic` values into the `.op` Newton
guess, where `MODEINITJCT` overrides them for junction devices; the port does
not seed `.op` with them).

Measured against analytic solutions (trap, `tstep` = max step): `uic` RC discharge
from `ic=2`, 10 us step: 5.9e-6 V; `uic` RL (`ic=0.5 A`), 10 us: 1.2e-6 A; `uic`
series RLC with inductor and capacitor `ic`, 0.5 us: 1.0e-4 V, 3.3e-6 A. Against C
(same decks, common 1e-3 relative / 1 uV / 1 pA bound): all 11 opt-in cases agree
to better than 3.1e-9 of the bound, with identical point counts (the step
sequences coincide again, including the `uic` step breakpoint).

## Nonlinear initial conditions (#99)

The same cards work when the circuit holds diodes, BJTs, MOS1 devices,
switches or behavioural sources. Exact C behaviour and its sources are tabled
in [M4_NONLINEAR.md](M4_NONLINEAR.md#nonlinear-initial-conditions-99); in short:

* **`.ic` without `uic`.** The transient operating point is the nonlinear DC
  solve (`CKTop`) with the `.ic` rows forced in **every** Newton load of every
  continuation stage (`bias::NodeForcing`, scaled by the source-stepping
  factor as `CKTsrcFact` scales them); `initial::irredundant_constraints`
  first rejects entries that contradict ideal sources. The Newton guess holds the
  `.nodeset` then the `.ic` values (`CKTic`). The point's trial state (charges,
  limited junction voltages, switch states) fills the accepted history; the
  constraint is released for the first step.
* **`.nodeset`.** Forced only in the `MODEINITJCT`/`MODEINITFIX` loads of the
  bias (and of `.op`, `.ac` and the first `.dc` points) and then released, so a
  multistable circuit lands in the hinted state (golden
  `m7_ic_latch_nodeset_op`). Under `uic` it remains a node initial condition.
* **`uic`.** No solve: C performs one `MODETRANOP | MODEUIC | MODEINITJCT`
  load. The port loads once with `TrialState::with_initial_conditions`, so each
  nonlinear device evaluates, and stores its charges and junction voltages, at
  its instance initial conditions: BJT `ICVBE`/`ICVCE`, MOS1
  `ICVDS`/`ICVGS`/`ICVBS`, unset components (and every diode) taken across the
  external terminals of the `uic` node vector, which holds only `.nodeset`/`.ic`
  values (so supply nodes read 0 V unless given). The diode's own `ic=` has no
  effect in C (see M4_NONLINEAR.md) and none here.
* **`off`.** Junctions held at zero in `MODEINITJCT`/`MODEINITFIX`, with C's
  device convergence test deciding when `MODEINITFIX` may end. In practice an
  `off` device that is not near zero volts makes C's direct operating point
  exhaust `itl1`, and dynamic gmin stepping chooses the state (golden
  `m7_ic_bjt_off_tran`).

Goldens: `m7_ic_diode_uic_tran`, `m7_ic_bjt_flipflop_tran`, `m7_ic_bjt_off_tran`,
`m7_ic_mos1_uic_tran` (transient) and the two latch operating points; see
[VERIFICATION.md](VERIFICATION.md#m7-nonlinear-initial-conditions-99).

## Source functions (#94, #95)

Independent V and I sources accept every standard ngspice transient function
except the noise/random/external ones. Syntax lives in
`src/netlist/parser/waveform.rs`; runtime semantics in
`src/devices/functions.rs` (SIN/EXP/SFFM/AM, PWL `td=`/`r=`) and
`pulse.rs` (PULSE count), following `vsrcload.c`/`isrcload.c`,
`vsrcacct.c`/`isrcacct.c` and `vsrcpar.c`/`isrcpar.c`.

| Form | Fields (C order) | Defaults resolved from `.tran` |
| --- | --- | --- |
| `SIN`/`SINE` | `VO VA [FREQ [TD [THETA [PHASE]]]]` | FREQ omitted or 0: `1/tstop`; others 0 |
| `EXP` | `V1 V2 [TD1 [TAU1 [TD2 [TAU2]]]]` | TD1, TAU1, TAU2 omitted or 0: `tstep`; TD2 omitted or 0: `TD1 + tstep` |
| `SFFM` | `VO VA [FC [MDI [FM [TD [PHASEM [PHASEC]]]]]]` | FC omitted: `5/tstop`; MDI omitted: 90, then limited to `[0, FC/FM]`; FM omitted or 0: `500/tstop` |
| `AM` | `VO VMO [VMA [FM [FC [TD [PHASEM [PHASEC]]]]]]` | VMA omitted: 1; FM omitted: `5/tstop`; FC omitted: `500/tstop` |
| `PULSE` 8th field | `NP` | positive: only `NP` periods, then V1; zero/negative/omitted: unlimited |
| PWL `td=` / `r=` | ordered scalar setters | `td` shifts every knot; `r` (a knot time below the last) repeats `[r, t_last]`; `r < -0.5` disables repetition |

Phases are degrees. Before its delay a SIN holds `VO + VA sin(PHASE)` and an
EXP holds V1, but SFFM and AM hold **zero** (C returns 0 for `time <= TD`), so
they jump at their delay unless `VO + VA sin(...)` vanishes there. A repeating
PWL jumps at each repetition boundary when `v(r) != v(t_last)`. Like C, the
source is evaluated once at a boundary (`vsrcload.c`'s fold: `v(t_last)` or
`v(r)` depending on which side the landing time rounds to); since the driver
reproduces C's breakpoint chain and `CKTtime += CKTdelta` landing arithmetic,
discontinuous repeats (`pwl(0 0 1m 1) r=0`, `pwl(0 0 0.3m 1) r=0`, a delayed
partial repeat) are bit-identical to ngspice.
OP/DC analyses without an explicit DC
value use C's time-zero value (`Waveform::time_zero`); the transient initial
point uses the left limit at `t = 0`, as C's `MODETRANOP` load does (an explicit
`dc` value only affects OP/DC, as in C).

The companion driver schedules breakpoints at accept time exactly like
`VSRCaccept`/`ISRCaccept` (`devices::SourceBreaks`, see the step-control
bullets above): C sets **no** breakpoints for SIN/EXP/SFFM/AM and neither does
the port, so steps cross their delay corners and the SFFM/AM delay jump as in
C; a voltage PULSE requests only the TD/TR/PW/TF corners of its
not-yet-truncated ramp (a ramp cut by a short period is crossed, not landed
on), and a count-limited PULSE stops requesting once `time > NP*PER`.
`Waveform::breakpoints_in` still enumerates a waveform's corners as a public
utility but no longer drives the transient step control.

Deliberate differences, all explicit errors rather than approximations:
negative delays (SIN/SFFM/AM `TD`, EXP `TD1`/`TD2`, as for PULSE `TD`); `r=`
that matches no knot or is not below the last knot (C's `E_PARMVAL`, checked
for every `r=` setter in order, so an invalid earlier one fails even when a
later one is valid); `r=`
before any PWL, a waveform setter after `r=` (C would keep a stale repeat
index) and `td=`/`r=` without a final PWL (C silently ignores them); more
fields than C reads. SFFM's MDI limit is silent (C warns once). ngspice's `xs`
compatibility mode, where the PULSE eighth field is a phase, is not modelled.
TRNOISE, TRRANDOM, EXTERNAL, PWL `file=` and expression-valued fields remain
`NotYetPorted`.

Verification: analytic unit tests per form and default; deck-level tests
(`tests/waveforms.rs`,
`tests/source_functions.rs`, including an analytic EXP RC
response under trap and Gear-2 and a `.four` of a SIN-driven RC: fundamental
gain/phase of the low-pass within 1e-3 and THD below 0.1 %). C goldens
`rc_sin_tran`, `rc_exp_tran`, `rc_sffm_am_tran` (AM as a current source),
`rc_pwl_repeat_tran` (continuous `r=` repeat) and `rc_pulse_count_tran`
verify under `compare::TRAN` with worst error 0.000 of the bound (and, with
the C-faithful step control, bit-identically). There is no golden for a
discontinuous `r=` repeat; `source_functions.rs` checks one against the
analytic RC response instead. Because C sets no SIN/EXP breakpoints, the
SIN and EXP decks carry a constant PWL marker source whose knots make C land on
the corners too; otherwise the comparison would interpolate C's plot across a
slope corner. Opt-in `c_source_functions.rs` compares 22 V/I sources (all forms
and defaults) with C's node voltages at all of C's timepoints (1e-9 relative),
their `.op` values, the `.four` THD and harmonics of a SIN-driven diode
clipper, and the documented divergences on unmarked decks.

## Device-driven breakpoints and delay history (ADR, #84)

**Context.** Until M10 the only transient breakpoints were source corners
(`SystemBreakpoints`), and every device history was a fixed set of state
slots rotated by `StateHistory::commit`. The lossless transmission line
(`tra/`) needs three more things from `dctran.c`: an accepted-waveform
history of variable length (`TRAdelays`, appended by `TRAaccept`, pruned once
older than `TD`), breakpoints requested by a device when it accepts a point
(`CKTsetBreak` from `DEVaccept`, at `t_prev + TD` when a wave's slope
changes), and a device step bound (`TRAtrunc`). LTRA (slice 8) needs the same
history (unpruned) and breakpoint path.

**Decision.**

* *Ownership.* `devices::delay::DelayHistory` lives in `StateHistory`, keyed
  by device ordinal, next to the fixed slots; `Circuit::state_history()`
  creates one per device whose `Device::delay_line()` is `Some`. A load reads
  it through `DeviceState::delay_history()` (`StateHistory::device_of`);
  `Circuit::load` takes the history by shared reference, so no trial,
  Newton iteration, rejected step or `observe_real` sample can change it.
* *Mutation only on acceptance.* `Circuit::accept_transient_point` asks every
  `DelayLine` for a `DelayUpdate` (start: `reset` with the `t = 0` samples;
  later: `drop_front` + `append` + requested `breakpoints`), validates all of
  them, runs the accept hooks, commits the fixed state and only then applies
  the delay updates, so a failure anywhere leaves both histories untouched.
  `accept_point` (DC sweeps, tests) never touches delay histories; a
  transient load without a started history is an explicit error.
* *Breakpoints.* Device requests go into C's breakpoint table
  (`devices::BreakTable`, `CKTsetBreak`) like the sources' own: at each
  accepted point the driver applies the `DEVaccept` requests in `dev.c`
  type order, current sources (`ISRCaccept`), then delay lines
  (`TRAaccept`, in load order), then voltage sources (`VSRCaccept`), with
  `CKTsetBreak`'s merge rules (an existing entry at most `CKTminBreak`
  later is replaced by the earlier request, a request at most `CKTminBreak`
  after an existing entry is dropped, a request in the past is C's
  "breakpoint in the past" error). The step that lands on a device
  breakpoint is treated exactly like one landing on a source corner. Left/
  right source limits are unchanged; a device breakpoint is not a source
  discontinuity.
* *Step bound.* `Driver::truncation_limit` also takes the tightest
  `DelayLine::timestep_limit` of the converged trial (solution and time),
  with C's `CKTdeltaOld` indices. A bound at or below zero rejects the trial
  and is then raised to `delmin`, as `dctran.c` does.
* *Step history quantities.* Delay lines see `CKTdeltaOld[0..3]` (`[dt,
  previous, the one before]`, not-yet-taken steps as `CKTmaxStep`) and the
  sample-spacing threshold of `TRAaccept`, the XSPICE build's `CKTminBreak =
  10 CKTdelmin`, the same distance the breakpoint table merges with.
* *Other backends.* There is no other transient backend: `backend=diffsol`
  is an explicit error for every circuit. `uic` with a delay line is
  `NotYetPorted` (the impulse check has no line formulation).

**Consequences.** Circuits without delay lines take exactly the old path:
no device requests reach the table, and `accept_transient_point` reduces to
`accept_point`; every existing golden and test is unchanged. LTRA (slice 8)
reuses the history (with `drop_front = 0`: it convolves every accepted point),
the breakpoint table and the step-bound hook with its own `DelayLine`; the only
addition was the run's `reltol`/`abstol` in `DelayContext` (C's `CHECK` in
`ltraacct.c` and the `compactrel`/`compactabs` defaults). Device code is in
[TRANSMISSION_LINES.md](TRANSMISSION_LINES.md).
Tests: `tests/delay_lines.rs` (a probe device: exact landing on a requested
breakpoint, history equal to the accepted points under forced rejections,
atomic failure, backend refusals) and `companion.rs` unit tests of the
merge rules.

## Gear `maxord` 3–6 (#98)

C references: `cktsopt.c` (`maxord` clamped to `1..=6`), `nicomcof.c`,
`niinteg.c`, `nipred.c`, `cktterr.c`, `dctran.c`, `cktsetup.c`.

**Order policy.** `dctran.c` has exactly one order change upwards: after an
accepted order-1 step with `CKTmaxOrder > 1` it probes order 2 and keeps it
when the estimate allows more than `1.05 dt`. Breakpoints and Newton failures
return to order 1. Nothing raises the order to 3 or beyond, for either method,
so in ngspice `maxord` only distinguishes 1 from "more than 1" (the reference
binary writes byte-identical rawfiles for `method=gear maxord=2`, `3` and `6`).
The companion driver follows the same policy: `maxord` 3–6 are accepted for
`gear` and `trap` and run exactly like `maxord=2`. An order-raising policy
beyond ngspice (SPICE2 or Xyce style) would diverge from C and is not
implemented.

**Integrator operations.** `maths::integrator` implements every Gear order
1–6 for direct use: the variable-step corrector (`nicomcof.c`'s normalized
Vandermonde system, evaluated in closed Lagrange form; order 2 keeps its
original closed form so Gear-2 runs are bit-identical to before), the
predictor (`CKTagp`, Lagrange extrapolation), `NIintegrate` and the `CKTterr`
estimate with `gearCoeff` and the `k`-th root (`sqrt`, `cbrt`,
`exp(ln(del)/k)`). `StepHistory` keeps six accepted steps (C
`CKTdeltaOld[1..=6]`) and `StateHistory` seven accepted state vectors
(`devices::ACCEPTED_DEPTH`, C allocates `max(2, maxord) + 2`). Verification is
in [VERIFICATION.md](VERIFICATION.md#gear-maxord-36-98).

## Output policy

The plot holds **every accepted time point with `time >= tstart`**, exactly like
C's rawfile (`CKTdump` runs after each `CKTaccept`; the first row is the DC
point when `tstart = 0`). The `.tran` step is not an output grid and no samples
are interpolated, so no sample can span a source breakpoint, and every
breakpoint inside the run has a sample. C writes no second sample at a jump and
neither does this driver: the sample at a jump is the left limit and the next
sample is the first right-limit step. `xtask/src/commands/tran.rs` consumes such plots
(a single sample at a breakpoint serves both limits, exact for the continuous
capacitor voltage/inductor current). Consumers that need a regular grid resample
inside an interval between two samples (never across a breakpoint), as the
comparator does. The simulation always starts at `t = 0`; `tstart` only
suppresses earlier rows.

The rows need not be stored. `companion_transient_into` (and
`AnalysisPlan::run_into`) lends each row from reusable scratch to a `PointSink` as
it is accepted, after announcing the plot header before the initial
operating point, and signals completion before recording final load state.
The collecting adapter and rawfile spool share this single driver path.
`spice-rs simulate` chooses the consumer for each scheduled plot, as C's
`CKTdump`/`OUTpData` do, whenever no print, measurement or Fourier consumer
needs the whole plot.

## Measured accuracy (physical-error limits)

Analytic cases (`tests/companion_transient.rs`), unit step
into RC / RL (tau = 1 ms) and the series RLC (R = 10, L = 1 mH, C = 1 uF, zeta =
0.158), maximum step `h` set by `tmax` with truncation limiting disabled
(`rtol=1`):

| Case | method | h | max error | limit asserted |
| --- | --- | --- | --- | --- |
| RC v(out) | trap | 100 us / 50 / 25 | 2.6e-4 / 6.9e-5 / 1.8e-5 V | 4e-4 V, ratio 3.4 to 4.6 per halving |
| RC v(out) | gear | 100 us / 50 / 25 | 1.1e-3 / 2.8e-4 / 7.1e-5 V | 1.5e-3 V, same ratio band |
| RL i(l1) | trap, gear | 100 us / 50 / 25 | 2.6e-7 ... 1.8e-8 A (trap), 1.1e-6 ... 7.1e-8 A (gear) | 4e-7 A, 1.5e-6 A |
| RLC v(out) | trap | 4 us / 2 / 1 | 3.0e-3 / 7.6e-4 / 1.9e-4 V | 6e-3 V at h = 4 us |
| RLC v(out) | gear | 4 us / 2 / 1 | 1.2e-2 / 3.0e-3 / 7.7e-4 V | 2e-2 V at h = 4 us |

Both rules show the expected order 2 (error / 4 per halving of `h`). Under
truncation control only (`tmax = 2 ms`) tightening `reltol` from 1e-3 to 1e-5 to
1e-7 reduces the RC step error by more than a factor of five at each stage. A
PULSE-driven RC (corners at 1 ms, 1.2 ms, 3.2 ms, 3.3 ms and the next periods)
lands on every corner within 1e-15 s and keeps the order-2 trend; the
backward-Euler restart step after each corner puts a floor under the last
halving of Gear-2.

Against C (`NGSPICE_BIN`, opt-in `c_companion_reference.rs`, same deck text, both
resampled at common times with 1 us / 1 pA absolute floors and
`1e-3 |C|` relative): the PULSE and PWL RC decks, the series RLC deck and the
committed `rc_transient.cir` all agree far inside the bound. The step sequence of the
port reproduces C's (identical point counts for the RC and `rc_transient`
decks; first steps equal to 1e-15 relative), because the controller follows
`dctran.c`; this is a measured outcome, not a requirement. Tolerances are
`xtask::compare::TRAN` (ngspice's own `reltol`, `vntol`, `abstol`); no tolerance
was loosened and no golden was recaptured.

`cargo xtask golden verify` registers `rc_transient` with `compare::TRAN` against
the committed `conformance/golden/rc_transient.raw` (11 interior instants plus
both limits of the single in-run breakpoint; worst error 0.000 of the bound).

## Limits

* Devices: those `spice-rs devices` lists as `ported` or `bounded`; each
  device guide states its transient limits.
* No order above 2 is ever used (as in C; `maxord` 3–6 are accepted and run
  as 2); `.ic`/`uic`/instance `ic=` exist only on this
  driver.
* No predictor (`PREDICTOR` is optional in C); the previous solution seeds Newton.
* No `gmin`/source stepping: a floating or source-looped DC bias is an error.
* General DAE structure is not analysed (no index check); a singular trial
  matrix is an explicit error naming the unknown, as `NIiter` reports it.

### Resolved segmented timing

Programmatic transient inputs may carry a validated `TransientSchedule`
instead of positional time operands. Output intervals and integration ceilings
are independent, ordered absolute-time partitions of the same duration. The
output grid starts at the output gate, includes subsequent segment boundaries
and the final stop once, and is generated lazily. Under UIC the initial zero
time row remains suppressed. Integration continues from time zero regardless
of the output gate.

The adaptive driver lands on output samples and ceiling changes without
resetting accepted integration history or treating timing boundaries as physical
discontinuities. Coincident source events retain physical-event precedence.
The initial output interval remains the run's source timing reference; varying
source defaults require explicit source-policy binding before execution.
The minimum step policy uses the smallest resolved integration ceiling.
Native positional transient inputs retain their adaptive accepted-point output.

### Measured LTE preparation (#304)

Compared release builds of `fc24ab89577cc419389cb5a3e2736c4825b12246`
and `e55e901c917c4eb28a507223a7c5c06d0dd6c92c`, with the same pinned
nightly compiler and managed cache. Six circuits (small, bank, ladder and
stiff RC, BSIM4, diode recovery), both integration methods and both LTE modes
produced identical binary payloads across all 24 cases (2,166,470 binary64
values, including the accepted time grids). Seven paired CPU-time runs and
five paired `perf stat` runs per case used the same pinned core. Sums of
per-case medians:

| Method / LTE | CPU base / prepared (ms) | Retired instructions base / prepared |
| --- | ---: | ---: |
| Gear / voltage | 455.451 / 396.837 | 4,210,205,876 / 3,773,458,162 |
| Trap / voltage | 788.914 / 717.569 | 7,204,099,886 / 6,874,197,441 |
| Gear / charge | 226.331 / 225.204 | 2,023,757,125 / 1,966,727,885 |
| Trap / charge | 206.139 / 202.090 | 1,864,148,599 / 1,812,280,308 |

All 24 retired-instruction counts decrease. Individual CPU measurements
vary: diode Gear charge was 5.5% slower in CPU time despite 2.7% fewer
instructions, while stiff RC Gear voltage was 1.24x faster. Do not infer a
universal wall-time gain. DHAT cumulative allocation totals (blocks / bytes):

| Case | Base | Prepared |
| --- | ---: | ---: |
| RC bank Gear charge | 22,237 / 2,493,191 | 22,237 / 2,493,198 |
| RC bank Gear voltage | 22,567 / 2,784,349 | 22,335 / 2,572,932 |
| RC bank Trap voltage | 22,862 / 3,092,173 | 22,532 / 2,778,836 |
| RC ladder Gear voltage | 23,182 / 3,425,293 | 22,761 / 3,017,316 |

The voltage ring allocates only during initialization, never on acceptance.
These are cumulative allocation counts, not peak resident memory. The
randomized scalar comparison covers nonuniform step lengths, all supported
orders, extreme values and error cases; the ring regression covers forced
breakpoint resets and wraparound.

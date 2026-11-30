# Roadmap

Milestones group bounded deliverables; issue-level dependencies, not an entire
previous milestone, determine what can start in parallel. The historical M0/M1
completion notes below describe those stages, not current solver availability.
[TODO.md](../../TODO.md) is the only detailed implementation checklist;
[NATIVE_SOLVER.md](NATIVE_SOLVER.md) records current
production limits. Each deliverable must retain green workspace validation and,
where observable from a deck, production comparisons against C data.

## M0 — Scaffold ✅

Cargo workspace, module boundaries (initially six crates), error vocabulary, CI task,
golden-data harness.

Exit criteria met:

- `cargo build`, `cargo test`, `cargo clippy -D warnings`, `cargo fmt --check` all pass
- `cargo xtask golden capture` drives the C `ngspice` binary and writes ASCII rawfiles
- every unimplemented entry point returns `SpiceError::NotYetPorted` with the C file it will be ported from
- no external crate dependencies at M0 completion (the later `new-parsing`
  branch adds winnow deliberately)

## M1 — Netlist front end (fixture and round-trip gate closed by #22)

Parse a deck into `netlist::Netlist`: title, device instances, `.model`,
`.subckt`/`.ends`, `.include`/`.lib`, `.param`/`.option`, analysis cards.

- winnow card-parser combinators over the existing tokenizer on `new-parsing`;
  expression combinators when parameter evaluation lands
- `.param` evaluator behaviour from `src/frontend/numparam/spicenum.c` and
  `xpressn.c`, with preprocessing in `src/frontend/inpcom.c`
- `gnd` → `0` aliasing applied at parse time, controlled by `no_auto_gnd`

**Guide correction:** `src/frontend/parse-bison.y` is an expression grammar,
not a deck grammar. `inppas*.c` are circuit input passes (models, devices,
initial conditions, shunts), not a `.param` evaluator. `ifeval.c` evaluates
behavioural-device expression trees; it is not the specification for `.param`.

### M1a — Linear syntax ✅

- scalar R/C/L values and named scalar instance parameters
- V/I leading or explicit DC and AC magnitude/phase, including AC defaults
- title, terminal order, numeric spelling and source locations preserved
- lowercased identifiers; ground aliasing restricted to terminal positions
- analysis cards retained as requests with **unvalidated** arguments
- `.end` stops parsing; other directives and device grammars fail explicitly

At M1a completion, `rc_divider`, `rc_lowpass_ac`, and `rlc_series` parsed into
real ASTs and five fixtures returned specific `NotYetPorted` errors. M1b's
model/diode slice below additionally unlocks `diode_dc`. Parsing does not imply
simulation: device implementations and analysis drivers were stubbed at that
stage. Main now includes the bounded linear engine described below.

M1a checks: parser fixture/unit regressions, CLI exit-contract tests, and an
opt-in C oracle comparing scalar AST parameters with live C instance queries.
See `VERIFICATION.md`. Token/AST snapshots (#21) and the normalized deck writer (#20) are
implemented and exercised by the #22 gate.

### `new-parsing` — Winnow backend ✅

Reimplemented the M1a semantic parser with winnow 1.0.4, using borrowed token
streams, card alternatives, optional/repeated parameters and committed errors.
The deck loader and tokenizer are unchanged; all M1a behaviour is retained.
Combinator regressions cover backtracking, required values, overflow, trailing
tokens and byte-based source positions. No remaining M1 syntax is unlocked by
this rewrite. See `ARCHITECTURE.md` for the dependency justification.

### M1b — Models and nonlinear instance syntax (partial)

Implemented bounded model/D/Q/M slices:

- scalar `.model` cards for D/BJT/MOS/R/C/L families, with lowercased identifiers,
  ordered textual assignments and the first explicit raw `level` value
- optional outer parentheses and C-style comma/whitespace assignment delimiters
- two-terminal D instances, model references, leading area and named scalar
  geometry/IC/temperature parameters; `perim` maps to `pj`
- C's leading-area precedence after named assignments, with opt-in model/diode
  scalar queries and fixture/CLI regressions

- three/four-terminal Q instances, first-declared-model disambiguation and
  leading area applied after scalar assignments; omitted substrate stays omitted
- four-terminal M instances with ordered scalar geometry and IC components;
  no unlabeled MOS values, binning or extra/thermal ports; vector ICs added below
- read-only top-level declaration indexing before `.end` for Q/M forward
  references, without leaking names across scopes or parser calls

`diode_dc`, `bjt_ce` and `mos_inverter` now parse, bringing supported fixture decks
to six. Q/M need declared names for arity. The current checkout additionally
retains declared-model R/C/L forms and omitted values (#11), including forward
references and pre-/post-model scalar precedence. Device-owned top-level
resolution, family/level checks and bounded diode inputs are implemented (#17);
see [MODEL_SCHEMAS.md](MODEL_SCHEMAS.md). PR #51 merged these prerequisites.
This checkout adds bounded model-backed passive arithmetic (#19);
see [PASSIVE_MODELS.md](PASSIVE_MODELS.md). No nonlinear arithmetic is implemented.

This checkout additionally implements #8/#10: positioned numeric PULSE/PWL,
bare OFF and model-family tail flags, and Q/M partial/full IC vectors in ordered
setter storage. `rc_transient` now parses (seven of eight fixture decks).
Factories reject the new unimplemented runtime semantics. See
[FRONTEND_VALUES.md](FRONTEND_VALUES.md) for arities, limits and C references.
Thermal/sensitivity/CIDER forms and extended passive forms remain pending.

### M1c — Ordered scoped cards and source resolution (#12 / #13)

This checkout retains nested `.subckt`/`.ends` bodies, X instances and
unevaluated formal/instance parameters, with structural and scope-local
model-name diagnostics. `.include`/`.lib` resolution is source-relative and
bounded, with indexed canonical file/section cycle checks and preserved source
provenance. All eight fixture decks parse (the M1 round-trip gate is #22); with
#18, `subckt_divider` also simulates through the production `.op` path and
verifies against its C golden. See [FRONTEND_STRUCTURE.md](FRONTEND_STRUCTURE.md)
and [SUBCIRCUITS.md](SUBCIRCUITS.md).

### Remaining slices

1. **M1b:** further model/device/passive forms beyond the documented bounded
   subset. No nonlinear arithmetic or waveform deck evaluation yet.
2. **M1d, #14–16:** expressions, parameter evaluation, `.option` and `.global`.
3. **M1d, #20–22 (done):** normalized-deck writer, token/AST snapshots and full
   eight-fixture round-trip gate. Subcircuit circuit elaboration (#18) landed in
   M5 wave 1.

Exit criteria (met by #22, `tests/m1_gate.rs`): every deck in
`conformance/netlists/` round-trips AST -> normalised deck text -> AST with
semantic equality and a writer fixed point, with committed token/AST snapshots,
combined include/subcircuit/param/option fixtures and explicit negative cases.
Still outstanding and not claimed: any nonlinear simulation (a D/Q/M
parse is syntax only), `{expr}` option values, quoted `'expr'`, `.func` and
directives inside a body. Subcircuit flattening/scoping (#18) is implemented
([SUBCIRCUITS.md](SUBCIRCUITS.md)). C parser oracles stay opt-in. Track concrete work in the central
[`TODO.md`](../../TODO.md).

## M2 follow-up — Linear-core verification and documentation

The original linear-core goal is implemented: scalar R/C/L/V/I elaboration,
dense/sparse real/complex LU (faer at the time; the SPARSE 1.3 port since
M10 wave 0.5), `.op`, independent-source `.dc` and complex
`.ac`. Production DC comparisons retain **1e-12 relative + 1e-15 absolute**;
AC retains **1e-10 + 1e-12**. M2 is follow-up, not a solver reimplementation.

The GitHub milestone groups Rust-engine golden verification (#7), bounded
model-backed passive elaboration (#19) and historical documentation correction
(#49). `cargo xtask golden verify` now covers 26 committed fixtures with no
exclusions; at M2 delivery it covered three linear fixtures and reported five
excluded ones. See
[VERIFICATION.md](VERIFICATION.md#rust-engine-golden-verification).
PR #51 merged #11/#17, and their acceptance suite passes. This checkout
implements #19's bounded passive arithmetic and C/production checks, pending
merge. The M2 merge gate is not complete merely because this branch passes.

Exit gate: all three issue slices merged with production/failure-path tests,
justified relative and near-zero absolute bounds and accurate capability docs.
Preserve finite/rank/residual checks and explicit unsupported cases.

## M3 — Reactive elements and transient analysis

Main included complex AC and a separately selected, bounded adaptive BDF API
(diffsol, removed in M10 wave 0.5). This did **not** complete M3 or change its trap/Gear-2 goal.
Trap/Gear order-1/2 integration (#23), trial-versus-accepted device state (#24),
C/L companion stamps (#25), PULSE/PWL evaluation (#9) and the adaptive companion
driver for linear circuits (#26, [TRANSIENT.md](TRANSIENT.md)) exist. The
**RC/RL/RLC/PWL, Gear-2, floating/coupled-capacitor, RLC AC and initialized-state
(`.ic`/`uic`/`ic=`) exit gates against C goldens are closed** (#48; `cargo xtask golden verify`, `tests/m3_gate.rs`,
[VERIFICATION.md](VERIFICATION.md)). Runtime higher-index constraints remain
unsupported: #29's formulation/prototype gate is delivered, but enabling
requires #69–#72. Nonlinear charge is bounded by the M4 support table, not
universal nonlinear initialization/physics. General MNA DAEs are not supported.

C, L, and the numerical integration machinery.

- trapezoidal and Gear-2 integration (`src/maths/ni/`)
- companion models for C and L, `.ic`, `.nodeset`
- `.tran` driver with adaptive timestep and truncation-error control
- `.ac` small-signal analysis over the complex MNA system

Exit criteria: RC and RLC golden fixtures for `.tran` and `.ac` (met for the
linear decks, including the initialized-state `.ic`/`uic`/`ic=` fixtures of #27;
higher-index runtime constraints and physics beyond the M4 subset remain open).

## M4 — Nonlinear devices

Diodes and MOS level 1, with Newton–Raphson.

- `.dc` sweep, source stepping, `gmin` stepping, `.option` convergence limits
- diode, MOS1, and BJT models
- `.model` parameter handling with typed parameters and range checks

Exit criteria: diode rectifier, MOS inverter and BJT bias fixtures match C.

## M5 — Usability

Wave 1 merged on `main`:

- ✅ subcircuit instantiation semantics (#18): `.global`, hierarchical naming,
  parameter passing/scoping and per-instance models
  ([SUBCIRCUITS.md](SUBCIRCUITS.md))
- ✅ the `spice-rs simulate` command (#6): one analysis through the production
  runner, ASCII rawfile output ([CLI.md](CLI.md))
- ✅ binary rawfile read/write (#45), so binary C rawfiles can be consumed
  ([RAWFILES.md](RAWFILES.md))

Wave 2 merged on `main`:

- ✅ bounded `.save`/`.print` output selection (#42): typed positioned requests
  projected into the written rawfile in C `dbs` order with first-wins dedup, a
  `.print` text table and pre-publish failure for unsupported/unresolvable
  requests; `.plot` remains unported ([OUTPUT_SELECTION.md](OUTPUT_SELECTION.md))
- ✅ bounded `.measure`/`.meas` measurements (#43): `FIND <operand> AT=`,
  `MIN`/`MAX`/`AVG`/`RMS`/`INTEG` (`/INTEGRAL`) with `FROM`/`TO`, and
  `TRIG … TARG …`, evaluated over the full plot before output selection narrows
  the rawfile ([MEASURE.md](MEASURE.md))

Final deliverable:

- ✅ bounded `.four` (#44): final complete transient period, physical-time
  resampling/quadrature, DC/peak amplitude/window-referenced phase/THD, bounded
  harmonics and explicit failures ([FOURIER.md](FOURIER.md))

All six bounded M5 deliverables are complete. `cargo xtask golden verify`
reports **26 verified fixtures with no exclusions**; stable/MSRV tests report
**799 passed / 37 ignored**, and all **37 opt-in live-C** checks pass. This
completes the defined milestone, not full SPICE parity: `.plot`, multi-analysis
CLI scheduling, interactive Fourier commands and the documented extended forms
remain outside the delivered subset.

## Follow-up — Numerical robustness and higher-index DAEs

The defined three-issue bounded milestone is delivered:

- ✅ #46: opt-in library dense/sparse/complex equilibration, finite bounded
  transforms, owned metadata and original-unit residuals ([EQUILIBRATION.md](EQUILIBRATION.md)).
  Default factors/drivers do not opt in automatically.
- ✅ #47: public-backend audit, deterministic guard regressions and measured
  example-only batching. Production policy is retained; **no enabled speedup or
  formal uniqueness certificate** ([SPARSE_RANK_DIAGNOSTICS.md](SPARSE_RANK_DIAGNOSTICS.md)).
  The aggregate-contraction proof caveat is a separate reviewed-policy gate (#68).
- ✅ #29: fallible smooth constrained-RLC prototype/ADR, signed reconstruction,
  original/differentiated residuals, IC/rank/impulse tests and enabling checklist
  ([HIGHER_INDEX_DAE_ADR.md](HIGHER_INDEX_DAE_ADR.md)). Existing index-one runtime
  guards remain. Production waveform/adapter/integration/event gates are #69–#72.

Parent combined validation: **824 passed / 0 failed / 37 ignored** on stable and
Rust 1.89; both all-target Clippy checks clean, formatting/whitespace clean,
golden verify **26/0/0**, all **37 live-C** checks pass and **26 C goldens reproduce**.
Neither an ADR nor the bounded audit closes general DAE or formal-rank guarantees.

## Deliberately out of scope (initially)

BSIM-family and other advanced device models, XSPICE code models, OSDI/Verilog-A,
CIDER, the Tcl integration, the full numparam compatibility surface, and the
interactive command interpreter. Basic `.param` evaluation is still required
by M1; excluding the full numparam front end does not exclude that subset.
These are the parts of the C tree that make it 723k lines; the port aims for a
correct, fast core with a plugin-shaped device registry that can absorb models
later. See `MAPPING.md`.

BSIM is no longer "out of scope" but deferred: BSIM3v3.3 then BSIM4.7+ (#90) are
the first slices of **milestone M11**, moved off M10 so that M10 closes on the
device library defined in [M10.md](M10.md). The implementation plan for those
slices is [BSIM.md](BSIM.md).

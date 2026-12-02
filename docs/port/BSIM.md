# BSIM3 and BSIM4 (`M`, M11, #90)

**Status: native BSIM3 v3.2, v3.2.2, v3.2.3, v3.2.4 and v3.3 physical
kernels are bound through the shared prepared artifact.** Levels 8/49 select
the family from the first VERSION token and bind the final ordered revision
setter. The v3.2 and v3.3 source schemas are distinct; a v3.2 card does not
admit ACNQSMOD or LINTNOI. The solver owns physical series-prime and NQS
coordinates, sparse stamping, limiting, integration history and diagnostics.
All CAPMOD 0–3 modes and native QS/NQS AC, DC and transient behavior are
qualified for v3.2, with NOIMOD 1–4 noise including NQS. Native v3.3 QS
noise, independent NQS state/AC selectors, and exact augmented physical
Taylor germs are supported with their existing admission boundaries. Negative XPART, unqualified charge selectors and unsupported
analysis modes fail explicitly.

Native v3.2 setup and temperature events are separate from speculative
numerical preparation. Explicit L compounds LMLT on accepted setup; omitted
L resets first. Old revision junction densities retain accepted temperature
mutations only where native given bits allow them. Omitted CJ/CJSW reset on
setup and omitted CJSWG inherits the current stored CJSW. The exact model
setup transition is implemented in the producer, including circuit versus
explicit TNOM, and the solver stages all occurrences before publishing a
new history. Reset starts from the source; unchanged analysis retries do
not advance it.

Independent native ngspice 47 circuit fixtures in
`tests/fixtures/native_bsim3v32` cover 256 loaded DC/AC/noise circuits, 128
transient circuits with both channel orientations, and repeated setup,
temperature sweeps and reset. Native references include internal prime and
charge coordinates. Reproduce all four committed tables without modifying them
using `cargo xtask native-bsim3-fixtures --ngspice /path/to/ngspice-47 --check`.
The command uses independent ngspice 47 KLU decks, bounded execution, isolated
scratch storage, and exact binary64 comparison. Explicit `--capture` writes
new evidence for review; the default is read-only. The physical laws are
shared, not separate solver-side copies of the native model.

The mixed lifecycle fixture was reproduced byte-for-byte with the installed
ngspice 47 reference (executable SHA-256
`3e0f126c93dc66ac2b80ac3043eba5c57b0ee545aa323cdc06f59b3d86f6a70e`).
The separate 47+ reference at revision `059066b5` differs for nominal
temperature setup events in this matrix (138 of 448 rows, maximum relative
capacitance difference 5.85%). Do not regenerate this fixture against the
newer oracle without explicitly reconciling its setup semantics.

## HSPICE source-selected BSIM3

The prepared source binding accepts exact v3.2.4 and v3.3 artifacts from
the source preprocessor's level 49/53 projection, including CAPMOD 0–3
and qualified QS/NQS modes. It checks the artifact's physical release
against the occurrence parameter schema and scope. The v3.2 IC vector
is ordered VDS/VGS/VBS; v3.3 has separate scalar IC slots. Component
presence and the source OFF flag survive binding, including explicit
zero IC values. The trial/load policy consumes VBS/VGS/VDS in its
existing order and fills only absent components during UIC.

A prepared occurrence is already source-resolved: physical SI geometry
and source junction/overlap laws belong to the immutable artifact. It
never joins the native v3.2 accepted setup history and does not compound
LMLT on repeated analyses. Ambient and gmin re-preparation reuses the
artifact; candidate changes that alter source bin, release, charge layout
or nominal model temperature require transactional elaboration. The
solver allocates its existing physical prime and charge-deficit rows
from the actual artifact metadata; there is no duplicate source-specific
MOS equation implementation. Prepared source noise remains explicitly
unavailable.

**BSIM4 (4.8.3, `bsim4/`, levels 14/54) is ported and simulates every
analysis C supports for it:** `.op`, `.dc` (sources, temperature, instance
parameters), `.ac`, `.noise`, `.pz`, `.tf`, `.disto` (BSIM4 has no `DEVdisto`,
so it is linear there, as in C) and `.tran`, in every `capMod`, `mobMod`,
`rdsMod`, `rgateMod`, `rbodyMod`, `igcMod`/`igbMod`, `tempMod`, `mtrlMod`,
`gidlMod`, `dioMod`, `tnoiMod`/`fnoiMod` and NQS (`trnqsMod`/`acnqsMod`)
selection, checked against the FMA-free reference C and independent physical
accuracy tests (original bit parity is not a constraint on numerical fixes;
see [BSIM4](#bsim4) below), and DC/AC `.sens` (`sens.rs`, see
[SENSITIVITY.md](SENSITIVITY.md)). The B3-0/B4-0
physical-unit audit of `Parameter::input_unit` is still partial.

This guide is the implementation plan for **milestone M11**. #90 moved off M10 so
that M10 closes on the device library defined in [M10.md](M10.md); the issue
keeps its acceptance criteria and lands here.

## Scope

1. **BSIM3v3.3 first** - `src/spicelib/devices/bsim3/`, which is what
   `level=8`/`49` with `version=3.3` or with no version string selects.
2. **BSIM4.8+ second** - `src/spicelib/devices/bsim4/`, the default for
   `level=14`/`54`; the issue's "BSIM4.7+" is covered by it being newer than
   `bsim4v7/`.

Explicit non-goals: BSIM-SOI (`bsim3soi_{fd,dd,pd}`, `bsimsoi`), HiSIM2/HiSIM-HV,
and the older `bsim3v1`
and `bsim4v5`/`bsim4v6`/`bsim4v7` variants. A `version=` string that selects one
of those stays an explicit `NotYetPorted` naming its C directory - never a
silently substituted model.

## Prepared BSIM1 / BSIM2

Levels 4 and 5 select the distinct Berkeley BSIM1 and BSIM2 kernel families.
The solver binds their typed model and instance parameters, declaration-scoped
artifacts, source-level OFF and IC settings, and explicit intrinsic drain/source
rows. The shared producer owns current, charge, noise, and the family-specific
ABI 4 trial policy. Changing series-node topology requires re-elaboration.

The independent reference decks in tests/fixtures/legacy_bsim cover both
polarities and orientations. For inverse-mode AC the C load and AC functions
use inconsistent charge derivative slots; the reference therefore also
contains a forward-equivalent circuit with drain/source-specific geometry
and overlap parameters permuted. DC is checked against the direct C deck.

## Size, measured

| C files | Lines |
| --- | --- |
| `bsim3/b3ld.c` (the DC/transient load) | 3,191 |
| `bsim3/b3temp.c` | 894 |
| `bsim3/b3set.c` | 1,205 |
| `bsim3/b3check.c` | 396 |
| `bsim3/b3mpar.c` + `b3par.c` (param plumbing) | 1,919 |
| `bsim3/b3acld.c`, `b3pzld.c`, `b3noi.c` | 1,191 |
| `bsim4v7/` replacement set (for scale) | 15,959 |
| `bsim4/b4ld.c` | 5,623 |
| `bsim4/b4mpar.c` | 3,685 |
| `bsim4/b4temp.c` | 2,408 |
| `bsim4/b4set.c` | 2,779 |
| `bsim4/b4check.c` | 935 |

BSIM3 `b3.c` has **429 model entries** (425 distinct IDs, four redundant
`vtho` aliases) and **49 total instance entries**: **19 settable** and **30
ask-only**. The earlier count of 19 referred only to instance inputs, not the
whole IFparm array. BSIM4 `b4.c` has 897 model and 44 settable instance entries.
Input types, aliases, table order and read/write access all matter; a table
entry alone is not a supported equation or observable.

## Why not reuse the `mos` shell?

`devices::mos` (`src/devices/mos.rs`) exists because MOS1/2/3/6/9 share ngspice's
classic MOS interface: four terminals, a normalized device frame, junction
geometry and a `mosXnoi.c`. BSIM3/BSIM4 share none of it:

- their own state layout (`CKTstate0` slots per `b3ld.c`/`b4ld.c`, not the
  classic `qgs`/`qgd`/`qbs`/`qbd`/`cd`/`cgm` shape);
- a different node set (drain/source primes plus the `b3trunc.c`/`b4trunc.c` LTE
  slots, and BSIM4's `rbodyMod`/`rbodymod` internal bulk node);
- `b3check.c`/`b4check.c` diagnostics that alter or reject cards;
- `capMod`/`mobMod`/`rdsMod`/`igcMod` mode selection inside the load, not a
  fixed equation set.

So BSIM gets its own module tree (`src/devices/bsim3/`, `src/devices/bsim4/`)
behind the same `Device` trait, exactly as `devices::hfet` does for the `z`
family. The `mos` shell stays untouched.

## Slices

Each slice is independently landable and leaves the branch green; BSIM3 and
BSIM4 repeat the same shape.

### B3-0 · Tables and schema (no load)

- Generate the model/instance schema from `b3.c`'s `IFparm` arrays rather than
  hand-writing 429 entries: a small generator in `xtask` (a checked-in
  intermediate, not a build dependency) emitting a `schema` table plus the
  `(keyword, C field, unit)` map the setters need. C's table order is part of the
  contract (it is the `.sens` order and the `show all` order), so the generator
  must preserve it.
- Wire `levels()` to accept 8/49 for the BSIM3 factory and dispatch it; keep the
  unsupported `version=` strings explicit.
- Deliverable: `.model` cards from real PDKs parse and validate with C's
  defaults, checks and `b3check.c` diagnostics; `.op` still fails explicitly.

#### Implemented foundation (not the full B3-0 deliverable)

- `cargo xtask bsim3-schema --source /path/to/ngspice [--check]` reads six
  clean upstream files (`b3.c`, `bsim3def.h`, `b3mpar.c`, `b3par.c`, `b3set.c`,
  `b3temp.c`). It emits
  only interface facts into `src/devices/bsim3/parameters.rs`: keyword, canonical
  alias, numeric/symbolic C ID, setter destination, given bit, input type and
  access. It preserves all 429/49 entries in C order, records the source Git
  revision and rejects unfamiliar macros/types or ambiguous destinations.
  No C implementation, descriptions, headers or formulas are copied; Cargo
  and ordinary tests need no C source tree or generator invocation.
- `devices::bsim3::{model_parameters, ModelParameters::instance_parameters}`
  project ordered explicit setters. Duplicates and aliases retain last-set
  precedence and source locations; unset fields remain absent, not fake zeros
  or setup defaults. Model-level instance defaults are prepended in C's reverse
  order; model-level `m` is discarded. Physical units are provided only for an
  explicitly reviewed subset; `input_unit() == None` means unaudited.
- BSIM3 and BSIM4 share the ordered input dispatcher in
  `devices::bsim_model_inputs`. Family/version admission and typed parameter
  descriptors remain separate. Model setters retain textual order and source
  locations, while instance defaults are validated, reversed, then applied
  ahead of explicit instance setters with the instance geometry scale.
  Model-level multiplicity is validated but never inherited.
- `b3mpar.c` TNOM-to-kelvin and the distinct NPEAK/NGATE conversion thresholds
  are reproduced, as are checked `floor(x + 0.5)` integer setters. `b3par.c`
  scales lengths once and areas left-to-right twice (avoiding a spurious
  `scale^2` overflow), and IC expands in VBS/VGS/VDS fallthrough order.
- The winnow parser/writer preserve bare dotted MOS VERSION strings. The first
  VERSION selects the directory (`inpdomod.c`/`INPfindVer`), while its setter
  retains the last value where the selected family has a VERSION setter.
  The distinct v3.0 and v3.2 interfaces are supported; `3.1*` remains an
  explicit unsupported family rather than silently selecting v3.3. Quoted/expression versions remain refused;
  the C probes reject those forms too. The M grammar additionally recognizes
  `nqsmod`, `acnqsmod`, `geo`, `delvto`, `mulu0`; this enables input validation,
  not a simulation backend for them.
- `conformance/parser/bsim3_schema.cir` is a hand-authored PDK-shaped input
  probe with NMOS bins and PMOS, **not a foundry PDK or simulation golden**.
  Production tests exercise every model keyword and instance input, ask-only
  rejection, alias/flag/default/IC precedence, overflow, version round-trips,
  real bin selection and atomic factory refusal. Opt-in
  `c_bsim3_schema_reference` checks explicit fields against C on levels 8/49.

#### Native BSIM3 v3.0

Levels 8 and 49 with a first VERSION selecting v3.0 bind the distinct
`model_compact_intrinsic::bsim3v0` and `model_kernel_bsim::bsim3v0` artifact.
VERSION is a directory selector, not a physical model setter in this
release. The source interface is generated from the 354 model and 25
instance table entries. Raw ordered model inputs enter producer setup before
its setter conversions; SI instance geometry and ordered IC vectors enter
the occurrence compiler. The model-local setup is cached by nominal
temperature. The immutable artifact supplies the initial prepared
candidate, and the shared prepared-device engine owns circuit assembly,
companion storage histories, small-signal matrices, noise and physical
Taylor evaluation. There is no v3.3 substitute or duplicated compact law.

Series-prime rows and the optional signed charge-deficit equation come from
the artifact descriptor. The latter is a non-voltage coordinate scaled by
`NQS_STATE_SCALE`, initialized at equilibrium. The solver preserves explicit
OFF/IC start coordinates and uses the native cold-junction defaults.
Length/width edits can change bin selection; sheet-square edits and negative
XPART can change topology. Such edits re-elaborate rather than mutating an
existing layout. Explicit nonstructural numeric instance setters use their
MOS geometry scales; omitted values remain producer defaults. Candidate
geometry and temperature rebinding are checked against fresh elaboration.

`native_bsim3v0` exercises independent ngspice-47 DC, AC and noise
comparisons, transient trajectories, topology rebinding, initial
conditions and rejected history, and physical Taylor conservation.
The reference trajectory cases use diffusion-only NQS to avoid the
documented native drift stamping defects. Conservative producer physics
remains the authority outside those exact reference comparisons.
The shared prepared-device interface does not yet expose all typed
bias-dependent native instance asks.

#### Physical producer and native solver ownership

The accepted v3.3 physical implementation lives in `model-compact-intrinsic::bsim3v33` and `model-kernel-bsim::bsim3v33`, at the single pinned producer revision. The native solver retains the ordered source interface and maps validated raw model inputs and SI occurrence inputs to that implementation. The first VERSION selects the physical family; the last VERSION setter remains diagnostic data. Model defaults, temperature, size-dependent parameters, junctions and constitutive equations have one physical owner.

`ModelParameters::physical_model` creates a model-local preparation context. The elaboration batch shares it across occurrences of the same selected declaration; model check resets advance only after successful preparation and node binding. `prepare_occurrence` exposes the physical setup and its diagnostics for reference tests. `ModelParameters::setup_instance` is the single-occurrence source convenience. The producer artifact returns its already prepared reference candidate; temperature and gmin changes reuse the immutable artifact when nominal temperature is unchanged.

`devices::bsim3::device::Bsim3` owns native limiting, initialization, convergence, topology and the 28 ordinary state/history slots, plus three slots for an admitted transient NQS occurrence. One observed physical evaluation supplies DC operating-point observations, physical terminal residuals and Jacobians, and optional charge/storage. The solver integrates charge histories and stamps the common F/Q/J outputs; ordinary small signal and pole-zero use the same physical matrices; ACNQS instead selects the independently validated producer frequency-domain law. Bias-dependent noise coefficients come from the artifact and retain the native frequency law, generator names and ordering. The solver contains no second constitutive implementation.

DC is available even for unqualified storage modes. CAPMOD 0–3 use their distinct qualified quasi-static laws. Other charge selectors and negative XPART explicitly refuse charge-dependent analyses; ACM source/drain geometry remains unsupported. Sensitivity is unsupported. The device is linear for distortion, as in C.

For `NQSMOD=1`, the solver binds the producer's signed `charge_deficit` coordinate (`1e-9 C` per unit), after the series primes, as a constitutive unknown rather than an electrical voltage. The external terminals remain D/G/S/B. The state starts at zero in the operating point; the producer returns the complete augmented F/Q/J, and the companion integrator owns the accepted state and storage-rate history. The state equation is checked in amperes, not against an ordinary voltage tolerance. Electrical shunts do not target the state. Terminal charge and observations consume the same producer Q, with extrinsic storage only for transient NQS. For `ACNQSMOD=1`, the frequency-specific complex matrix replaces the ordinary small-signal stamp at the equilibrium point; this does not change time storage. If NQSMOD also selects a transient state, the AC law pins the reserved coordinate. No frequency-domain capacitance enters the transient history. NQS noise and ACNQS pole-zero are explicit unsupported analyses. The v3.3 derivative-array path binds the producer's exact order-0–64 F/Q/G/C germs, including the signed deficit coordinate. Each coefficient of electrical bias is referenced to the intrinsic source; the deficit is never voltage-referenced. The shared prepared bridge sums aliased MNA rows and columns, and records the three independent electrical charge pairs QB/QG/QD plus QSTATE in their native polarity/multiplicity normalization. QSTATE has no electrical incidence and participates in timestep control alongside the electrical charge pairs. ACNQSMOD alone uses the quasi-static time germ and the independent frequency-specific small signal. Executed physical guards are forwarded by site identity; candidate histories are disposable until the solver accepts the coupled limit. The v3.2 revision has its own scalar setup and storage laws, but does not advertise this Taylor capability.

The `bsim3_{defaults,setup,dc,device,schema}` tests cover source binding and native loading. Opt-in `c_bsim3_{schema,setup,dc,charge,device,small_signal}_reference` and `c_noise_reference::bsim3_noise_sources_match_c_batch_mode` compare against the C reference. Producer tests separately qualify physical derivatives and noise spectra; solver reference tests verify actual circuit behavior. Goldens under `m11_bsim3_{op,dc,ac,tran}` exercise end-to-end simulation.

### Slice status

| Slice | State |
| --- | --- |
| B3-0 tables/schema | done for the generated interface facts and explicit setters; the **physical-unit audit is partial** (`Parameter::input_unit` still returns `None` for unaudited keywords) |
| B3-1 temperature/instance setup | done (`b3temp.c`, `b3set.c` defaults, `b3check.c` diagnostics) |
| B3-2 DC load | done, differentially verified |
| B3-3 charges and transient | done for `capMod=0–3`/QS and NQS state binding; v3.3 exact derivative-array qualification in #340 |
| B3-4 small signal / noise | done for `.dc`, `.ac`, `.pz`, `.tf`, `.noise` and `.disto` (linear, as C); `.sens` refused |
| B3-5 goldens and binning coverage | done: `m11_bsim3_{op,dc,ac,tran}` and `m11_bsim4_{op,dc,ac,pz,noise,tran,bin_dc}` under `xtask golden verify` (binning end to end in `m11_bsim4_bin_dc`) |
| B4-0 tables/schema | done |
| B4-1..B4-4 BSIM4 setup, temperature, checks, load, small signal, noise, pole-zero | done; FMA-free C reference coverage and targeted physical numerics ([BSIM4](#bsim4)) |
| B4 `.sens` | done (DC and AC), bit-exact on every deck C completes; see [SENSITIVITY.md](SENSITIVITY.md) |

### Next: what remains

1. **NQS follow-ups:** independently qualify v3.3 NQS noise and ACNQS pole-zero; exact augmented v3.3 Taylor binding is implemented in #340.
2. **Bit-level fidelity** (#193). BSIM3 is a reimplementation, so its arithmetic
   is not C's operation order: the `m11_bsim3_tran` fixture needs
   `reltol=1e-5` because at the default tolerance its step sequence drifts
   from C's. Translating `b3ld.c` as BSIM4 was translated would close it.
   (Done since the first draft of this list: `BSIM3convTest`, `BSIM3trunc`
   on qb/qg/qd — C does register `DEVtrunc` — C's `MODEINITTRAN`/
   `MODEINITPRED` voltage selection, and `.disto` as linear.)
3. **`.sens`** (#192). The `cktsgen.c` device tables for BSIM3 (a fifth family of
   tables); no `.sens` curve is C-differential yet.
5. **Physical-unit audit** of the remaining `input_unit() == None` keywords.

## BSIM4

### Shared AC and pole-zero stamp construction

`stamp_common.rs` owns the orientation-dependent channel and substrate
conductances, gate leakage and resistance derivatives, external series
resistance, middle-gate overlap, bulk row, and distributed body network.
AC and PZ select their charge projection statically: AC supplies the
already frequency-scaled quadrature terms, while PZ supplies the
coefficient of `s`. The load routines retain their distinct NQS physics
and the original FMA/product/sum grouping, including the source diagonal
order and the PZ gate-row ordering. No additional roundoff or
reordering is introduced when local nodes alias.

The selector regression compares quasi-static AC against the evaluated
PZ pencil and exercises both drain/source orientations. An independent
before/after ordered stamp replay covered 2,304 combinations (four
gate modes, three body modes, series resistance, gate-current selectors,
both NQS selectors independently, two orientations and three numerical
fixtures); every complete AC and PZ stamp-stream fingerprint matched.
This includes signed zeros and non-binary-exact derivatives, and retains
the distinction between the AC relaxation kernel and PZ charge state.

### AC/NQS numerical accuracy (#89)

The AC kernel does not inherit all rounding choices of the C translation as
requirements. In `acld.rs`, 36 algebraic product/sum sites use explicit
fused multiply-add, primarily combining current and capacitive conductance
stamps. At high dynamic range the AC NQS transfer function is evaluated as

`Re = r²/(1+r²), Im = r/(1+r²)` with `r = 1/(ωτ)` when `|ωτ| > 1`; the
original low-frequency `Re = 1/(1+x²), Im = x/(1+x²)` form remains for
`|x| ≤ 1`. For the overflow of a product of two *finite* inputs, `Im` is
computed as `(1/ω)/τ`. This avoids squaring overflow for `|ωτ| > ~1e154`,
which previously changed a physically representable quadrature tail to zero.
The capacitance-to-real-conductance contribution computes `ω Im` before
multiplying the small capacitance, avoiding premature underflow. Invalid
nonfinite input physics still propagates IEEE nonfinites.

Acceptance tests cover the NQS transfer over 0–1e250, finite-input product
overflow, signed quadrature, conservation of a high-frequency device column,
all AC stamp shapes, nonlinear BSIM4 integration, and the committed C reference
fixtures. The C oracle remains valuable for equation/ordering checks, but
bitwise identity of its intermediate rounded expressions is no longer an
accuracy target. Other BSIM4 stages (geometry, temperature, nonlinear charge,
convergence and noise) remain separately audited under #89.

A 34-site FMA scalar-loop microbenchmark on Acer measured 12.82 ns/FMA vs
4.15 ns/unfused operation for generic `x86-64`, and 5.82 ns/FMA vs 4.29 ns
unfused with `target-cpu=native` (five-run median; includes black-boxed
operands, so these are not complete-device timings). The generic-target
software fallback has a measurable cost; the real device comparison must
include the full AC kernel and its source-level numerical error. We retain
FMA where its extra accuracy is meaningful, rather than assuming generic
throughput is unchanged.

The four existing `tests/bsim4_device.rs` OP/DC/temperature C-oracle
comparisons that exceed their pre-existing 1e-9 relative bound also fail on
an unchanged base commit; their separate diagnosis is tracked in
[issue #154](https://github.com/codeandsolder/ngspice-rs-fast/issues/154).
The AC/NQS changes do not execute in those cases and must not be used to
justify altering the established reference tolerances.


### BSIM4 noise trap-density conditioning (#89)

The flicker-noise kernel (`noise.rs`) removes its blanket
`clippy::suboptimal_flops` suppression (16 reviewed FMA sites) and now
retains physically measurable carrier depletion even if the factor
`1 - Vdseff*AbovVgst2Vtm` rounds to exactly one. The trap density
change is evaluated as `N0 * depletion` while depletion is small, rather
than subtracting two independently rounded large densities. This value
feeds both the B term and the factored quadratic C term
`(N0 - Nl) * (N0 + Nl) / 2`, avoiding cancellation in `N0² - Nl²`.
The A logarithmic term uses `ln1p(density_drop/(Nl+nstar))` over the
positive finite physical domain, falling back to the original clamped
formula for invalid or boundary values. The correlated thermal-noise
branch likewise uses its direct depletion product instead of
`1 - (1 - depletion)`, which would lose sub-ULP signal. No threshold
or temperature/state selector was altered.

The regression uses the actual flicker-noise model with charge depletion
`2^-55`, at which both old `N0 - Nl` and old `N0² - Nl²` are zero after
binary64 rounding, and verifies the logarithmic A and quadratic C
noise-density components against independent analytic expressions. Pinned
C full-noise goldens and all noise-mode integration tests provide the
normal-domain guard; the tiny-gradient result intentionally improves
on C's lost precision.

### Pole-zero NQS charge-partition accuracy (#89)

The PZ kernel (`pzld.rs`) no longer suppresses 40 FMA opportunities,
including six cancellation-sensitive drain/source charge-partition
Jacobian derivatives. These are evaluated as an algebraic fused product
plus the direct capacitance rather than a rounded product followed by
subtraction. The branch at `abs(qcheq) <= 1e-5*CoxWL` remains unchanged:
it is a physical model threshold, not a rounding artifact. The test
`pz_nqs_partition_derivative_retains_sub_ulp_cancellation` assembles an
actual `A+sE` PZ matrix whose analytic drain partition derivative is
exactly `2^-55`; un-fused multiplication rounds it away, while FMA
retains the derivative and equal-and-opposite source stamp (KCL).
The same branch uses C's NQS setup, state, mode and charge-node ordering.

### Geometry/perimeter accuracy (#89)

`geo.rs` removes another 28 blanket-fused-arithmetic suppressions in effective
source/drain perimeters and areas. For positive finite interior/end diffusion
resistances the equivalent parallel resistance now uses
`min(Rint,Rend) / (1 + min(Rint,Rend)/max(Rint,Rend))`; the older
`Rint*Rend/(Rint+Rend)` overflowed for both ~1e200 Ω legs and underflowed
for both ~1e-200 Ω legs, despite finite true resistance. The original
nonfinite-input propagation and warning behavior is retained. Geometry unit
tests include the analytic three-finger `Rsh/3` law from `Rsh=1e-200` to
`Rsh≈9e307`. Pinned C goldens pass for `m11_bsim4_bin_dc` (13 points),
`m11_bsim4_dc` (39 points), and `m11_bsim4_op` (1 point).

### How it is ported

Unlike BSIM3 (a free reimplementation), BSIM4 is **translated statement by
statement** from `bsim4/` for inspectable equation provenance; targeted
accuracy-first arithmetic changes are documented below. The BSIM4 sources
are licensed under the Educational Community License 2.0 with Berkeley's
terms of use, which allow modified redistribution with attribution (see
`NOTICE` and `LICENSE-ECL-2.0`). The translation keeps C's struct members:

- `cargo xtask bsim4-schema --source /path/to/ngspice [--check]` generates
  `parameters.rs` (897 model / 98 instance IFparm rows), `defaults_data.rs`
  (777 literal defaults) and `fields.rs`: every scalar member of
  `sBSIM4model` (1,824), `bsim4SizeDependParam` (224) and `sBSIM4instance`
  (370), named without the `BSIM4` prefix, with by-name accessors. No
  formula is generated.
- `set.rs` (`b4set.c`), `temp.rs` (`b4temp.c`), `check.rs` (`b4check.c`),
  `geo.rs` (`b4geo.c`), `load.rs` (`b4ld.c`, with `BSIM4polyDepletion`),
  `acld.rs`, `pzld.rs`, `noise.rs` (`b4noi.c`) and `cvtest.rs` follow their
  C files over those structs. `elements.rs` is `b4set.c`'s `TSTALLOC` order.
- `host.rs` is the slice of `CKTcircuit` the loads see: C's `CKTmode` bits,
  `CKTrhsOld`, `CKTstate0..2`, `NIintegrate`, matrix and RHS additions, on
  BSIM4-local node indices that alias exactly as C's node numbers do.
- `device.rs` implements those traits over the solver and maps the port's
  Newton phases to `CKTmode` (`MODEINITJCT/FIX/FLOAT/PRED/TRAN`, the `uic`
  `MODETRANOP|MODEUIC` load, `MODEINITSMSIG` for small-signal work).

### C behaviour the device reproduces

- **One struct per instance.** C's instance struct persists: each load reads
  members the previous load wrote (`BSIM4von` feeds `DEVfetlim`), and the
  convergence test (`b4cvtest.c`, run by `NIiter` in `MODEINITFIX` too, where
  an `off` instance is skipped) reads the last load's members and C's
  `CKTrhsOld`. The device keeps that struct and shares it with its
  `.dc @inst[param]` stand-ins.
- **Typed, ordered setup (#74).** Model preparation produces an immutable
  model-only prototype after independent defaults, selector normalization and
  dependent-default stages. The schema generator identifies 733 unconditional
  literal assignments from the pinned C model loop, checks the verified
  field/given pairs, exact numeric bits and absence of preceding member
  dependencies, and emits direct typed assignments. The public 777-literal
  fact table still includes conditional/selector defaults; those are not
  blindly applied. Given bits and explicitly supplied values are untouched
  by the independent stage. Dependent L/W/P leakage precedence, polarity,
  geometry and source-to-drain expressions remain explicit in C order.
  Prepared instances choose series, gate, body and NQS nodes before
  applying all aliases and returning node-creation requests in C order.
  Both setup stages are infallible after input/temperature validation.
  The instance ownership generator follows production Rust module declarations
  (including split load phases) at runtime and excludes test-only modules.
- **Setup once, check once.** `BSIM4setup` runs once; later `BSIM4temp`
  passes (another temperature, `.dc temp`, an instance-parameter point) work
  on the structs as left and skip `BSIM4checkModel`, whose `static` model
  name is already set. A deck whose model only fails the check at a later
  temperature therefore simulates, as in C.
- **`noiseAnalGiven`.** With `tnoiMod=1`, a deck that holds a `.noise`
  analysis gets drain/source primes in every analysis (`ModelContext::
  noise_analysis`).
- **Small signal.** AC, noise, pole-zero and the asks run C's
  `MODEINITSMSIG` load at the iterate the last DC load used
  (`NewtonSolution::values`), which reproduces C's `CKTstate0`. The AC load
  is reassembled at every frequency (its `x* = cap * omega` terms and the
  NQS terms use C's `CKTomega`), and noise generators are described at the
  analysis frequency (`b4noi.c`'s flicker law and `tnoiMod=2`'s correlated
  gate noise, `NevalSrc2`).
- **`NIintegrate` outside transient.** NQS integrates in every load and the
  `uic` load integrates all charges, with the zero `CKTag` of a fresh
  circuit.
- **Pole-zero re-runs `BSIM4setup`.** `CKTpzSetup` calls `DEVpzSetup =
  BSIM4setup` on a fresh matrix, and its `else` branches alias every
  drain/source/gate/mid-gate prime it created back to the external node and
  reset `qNode`; a second run (the zero search of `.pz ... pz`) creates a
  node again where that alias is ground. The device declares and loads each
  search's topology (`MatrixSetup::pole_zero_setups`), records `b4pzld.c`'s
  conductance and `s` statements in order, and SPARSE leaves the dropped
  rows out of the determinant as C does.

### Deliberate differences

Tracked in #189 (cross-instance and cross-analysis C state), #186
(reporting warnings), #187 (SOA checks), #188 (speed) and #194 (versions
4.5-4.7).

- `BSIM4checkModel` runs for every instance at its first setup; C checks
  only the first instance of each model name in its list (and any model
  whose name is a prefix of an already-checked one is skipped). Warnings
  are kept on the device (`Prepared::warnings`), not printed.
- `DEVsoaCheck` (`b4soachk.c`) is not ported: it only prints warnings under
  `.options warn`, which the port does not accept.
- A swept `.dc @inst[param]` point re-runs `b4temp.c` from the first
  (checked) structs, not from the previous point's; C's results agree
  because `BSIM4temp` recomputes every member it writes.
- After a `.tran` in the same deck, C's `CKTag` keeps the last step's
  coefficients and a later NQS `.op`/`.ac` integrates with them; the port
  uses zero.
- `.sens ac` after a `.tran` is refused: C's AC reset load reads the
  `capbd`/`capbs` the final transient load left, which the port does not keep.

### Verification

- Offline: `tests/bsim4_schema.rs` (tables, setters, factory, fatal check)
  and `tests/bsim4_device.rs` (9 decks: OP with gate and body resistance,
  PMOS `rdsMod` sweep, AC, noise with `tnoiMod` 0/2 and `fnoiMod` 0/1,
  `.pz` with the setup re-run, an NQS CMOS inverter transient, a width
  sweep and a check-once temperature sweep), bit-exact on macOS arm64 and to
  1e-9 elsewhere.
- Opt-in: `c_bsim4_schema_reference`, `c_bsim4_setup_reference` (every
  numeric model member after `b4set.c`, 4,430 values over five cards),
  `c_bsim4_temp_reference` (6,314 model/instance values after `b4temp.c`,
  check messages) and `c_bsim4_device_reference` (a mode-by-analysis matrix
  against `NGSPICE_BIN`).
- During the port, ~250 decks (every selector above, both polarities,
  binning, multi-instance, `off`, `ic=`/`uic`, Gear, `.tf`, `.disto`,
  `.dc temp`, `.dc @m1[w|l|nf|m|sa|delvto]`) were compared with
  `fidelity-tools/scripts/ulpcmp.py` against the FMA-free oracle: all
  bit-exact, except decks C itself aborts (fatal checks), which fail with
  C's messages. The conformance scoreboard is unchanged.

### Earlier quasi-static charge laws (`capMod` 0/1/2)

The shared producer implements each selector's own charge equations, partitioning and overlap law, with conservative terminal Jacobians. The same solver history and assembly path consumes all four quasi-static modes. Producer qualification includes independently differentiated charges, terminal transient currents, and native noise spectra; the native solver reference suite exercises the earlier modes through AC and transient.

### B3-1 · Temperature and instance setup

`b3temp.c` (894 lines) plus `b3set.c`'s geometry and *given*-flag handling:
BSIM3's `L`/`W`/junction geometry, `binUnit`, `m`, NQS/ACM choices, and the temperature
scaling of `VTH0`, `K1`, `K2`, `UA`, `UB`, `UC`, mobility and series resistance.
Binning (#109) resolves `l`/`w` before this runs; the port's resolver already
implements C's inclusive 1 nm edges and last-declared-match rule. `NF`,
`SA`/`SB`/`SD` and instance `dtemp` are not BSIM3v3.3 table entries; do not
accidentally import BSIM4 inputs into the BSIM3 schema.

### B3-2 · DC load (BSIM3 core)

`b3ld.c` without `capMod`: `b3set.c`'s mode checks, the `mobMod` variants,
`vth`, `Abulk`, series resistance/ACM and `rdsw`, `Vgsteff`/`Vdseff`/`DIBL`/`CLM`,
subthreshold, and the Newton stamps. Validate against C by name with the usual
relative **and** near-zero absolute tolerances, over PDK-shaped cards.

### B3-3 · Charges and transient

`capMod=0/1/2/3` charge partitioning, `XPART`, the `b3trunc.c` LTE slots, and
the `.tran` companion path. This is where the HFET1 lesson applies: every
charge **derivative** slot must survive into the accepted history (see
[MESFET.md](MESFET.md#hfet1-level-5-z-m10-h3-83)), because trapezoidal order 2
reads it back and a zeroed slot is invisible in DC but wrong in every edge.

### B3-4 · Small signal, noise, pole-zero

`b3acld.c`, `b3pzld.c`, `b3noi.c`. `.disto` and `.sens` stay explicit refusals
unless a slice takes them (`.sens` for BSIM is the same `cktsgen.c` walk as
#164 and would be a fifth family of tables).

### B3-5 · Goldens and binning coverage

PDK-style fixtures: at least one deck per `capMod`/`mobMod`/`rdsMod` mode the
port claims, a binned `.<n>` family end to end (binning resolution -> factory ->
`.op`/`.dc`/`.ac`/`.tran`), and a `b3check.c` diagnostic deck. Capture with
`cargo xtask golden capture`, review every value, keep existing goldens
untouched.

### B4-x · BSIM4

Done; see [BSIM4](#bsim4).

## Guardrails

- C stays a read-only reference. BSIM3 is reimplemented; BSIM4 is translated
  under its ECL-2.0/Berkeley terms with the attribution in `NOTICE`. Each
  function names the C file it follows.
- Unsupported modes, cards and `version=` strings fail with `NotYetPorted`
  naming the C file - never a substituted model, never a silently wider range.
- Generated tables are reviewed artefacts, not build output: they are committed
  with the C revision they were generated from, the way goldens record the
  binary that produced them.
- Ordinary tests need no C; PDK-deck comparisons remain opt-in via `NGSPICE_BIN`.
- Do not loosen tolerances or recapture existing goldens to make BSIM pass.

## First step

B3-0, because it is where the size is: if 429 schema entries plus the `(keyword,
field, unit)` map cannot be generated and reviewed, the rest of the plan needs
re-scoping before any load is written.

### Shared BSIM4 edge leakage

The drain and source edge adapters supply independent GIDL/GISL coefficients
and side-local voltages to one scalar/Taylor constitutive law. Both material
selectors and both GIDL modes share the oxide-field calculation. Mode zero
uses the reverse-junction cubic body factor; mode one uses the exponential
body factor with its configured clamp. The field exponential retains the
reference cutoff and linear tail. At the body clamp, the mode-one C stamp
retains its local body partial even though the physical voltage germ is flat
on the clamped side. The two derivatives are intentionally not conflated.

The edge-law tests independently evaluate the scalar formula and its local
finite-difference partials, including directional clamp germs. The circuit
reference matrix checks both polarities, terminal orientations, material and
leakage selectors, with asymmetric coefficients and independent gate/body
sweeps and AC terminal-current conservation.

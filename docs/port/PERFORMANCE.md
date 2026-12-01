# Representative performance workloads

Tracking issue [#96](https://github.com/codeandsolder/ngspice-rs-fast/issues/96).
This suite establishes the scalar implementation's numerical and performance
reference before changes to arithmetic, threading, SIMD or GPU execution.
Timing is descriptive, never a pass/fail threshold.

## Fixed work

The ordinary integration test runs small instances of every workload. The
nine ignored tests exercise larger deterministic cases. No external circuit
files, randomness, network access or C executable is required.

| Test | Full workload |
| --- | --- |
| sparse_ladder | 1,024 nodes, tridiagonal resistive Laplacian, 32 iterations per phase |
| sparse_mesh | 32 × 32 grounded resistive mesh, 24 iterations per phase |
| complex_frequency_ensemble | 24 × 24 mesh, shunt capacitance, 64 angular frequencies; fresh vs reused pivot order |
| rc_transient | 64 RC sections, finite rise/fall PULSE, 100 us transient, 100 ns maximum step |
| nonlinear_mixed | 48 heterogeneous CMOS inverter/diode branches (240 devices plus sources), 65 DC points; separate mid-transfer operating-point load |
| compact_models | 96 repeated BSIM3/BSIM4 instances on shared model cards plus individual resistors, 33 DC points; separate settled-bias load |
| bsim4_array | 96 BSIM4-only instances on one shared model card, 33 DC points; separate settled-bias load |
| compact_model_modes | 96 BSIM4 devices across both polarities and source/drain orientations, 12 selector combinations per polarity, multiple geometries; 33 DC points and separate settled-bias load |
| bsim4_array_load_kernel, bsim4_modes_load_kernel | 1,024 loads per sample at the settled bias, three samples; isolate scalar device evaluation, state writeback and bound assembly from analysis/encoding |
| rf_multiport | 8 equal-impedance ports on a reciprocal grounded RC network, 64 frequencies |
| ltra_history | lossy RLC line, periodic excitation, 300 ns transient, 200 ps maximum step; actual accepted/rejected/breakpoint counts |
| parameter_ensemble | 16 resistor values × 8 input voltages, sequential DC analysis and 128 independent DC solves |

Real matrices use edge stamps, strictly positive diagonal shunts and
binary-exact nonuniform conductances. A predetermined solution and a separate
matrix-vector product generate the RHS and check both forward error and absolute
residual. Complex RHS generation and residual checks use the real G and C
operators independently of complex assembly. Nonfinite values and zero pivots
fail; 1e-10 absolute is specific to these bounded-scale workloads.

Full decks check physical invariants: RC bounds, inverter endpoint polarities,
compact-model drain bounds, reciprocal/passive transmission, delayed response,
and the exact resistor-divider solution at every parameter point. DC load
kernels measure the real device stamp path at an established operating point
and check the loaded residual. Retained output is encoded and decoded
losslessly; non-retaining output checks plot count, row count and row width.
Existing live C conformance remains the detailed independent physics oracle.

## Direct nonlinear diode loading (#99, #164)

The finalized topology preserves the C device load order. Each diode samples
its model and accepted-state inputs, evaluates its complete junction physics,
and commits the MNA/RHS, charge and limiting state before the next device.
There is **no diode tile plan, buffering or separate SIMD load path**.
The explicit diode sampling/evaluation/commit decomposition remains useful
for independent numerical verification without changing scalar execution.

The previous homogeneous 64-lane load planner (#99) was retired after release
measurements showed that scalar gather/queue/commit was consistently slower
than direct scalar loading. An experimental four-lane portable-SIMD finish
for complete diode physics (#164) preserved all tested numerical bits but
also slowed complete device loading. On native Ryzen 7 4700U and generic
x86-64, and independently on Intel Celeron N4100, the overhead remained
material across 4–4,096-device networks; exact full-physics and simpler
diode model variants were both measured. No approximate vector exponential
or reduced model coverage was accepted.

The experimental branch commits, all three host/compiler results, individual
load/factor+solve medians and the reproduction harness are recorded in the
[issue #164 engineering log](https://app.notion.com/p/421f74be9020817eaefcd4ac4e1fb933).
Future vectorization must show **whole-load** gains with C-reference fidelity
before reinstating a batch planner. The regular diode physics tests, full C
golden verification and ordered scalar stamps remain the regression gates.

## Conservative BSIM4 physical Taylor laws (#324)

Shared constitutive scalar and differential arithmetic preserves the ordinary
reference load and adds the actual physical current and charge derivatives.
The optimized scalar implementation binds immutable transport and junction
inputs, skips structurally inactive charge terms, and keeps ordered sparse
stamps and history writes. The two isolated load kernels exercise 3,072
settled-bias loads per test, separate from full DC simulation.

Matched release builds of baseline `b3871556` and candidate `ff75949b` use the
same benchmark source and lockfile, pinned nightly-2026-11-23 and managed
sccache. The same two binary artifacts were replayed on both Ryzen hosts.
The following are median paired changes in retired user instructions and
cycles; negative means less work. The quiet 4900HS CPU 13 comparison used
16 interleaved candidate/baseline pairs and interleaved identical-binary
A/A controls. The 4700U CPU 3 comparison used 12 pairs with the same design.

| Workload | Instructions | 4900HS cycles (95% bootstrap interval) | 4700U cycles |
| --- | ---: | ---: | ---: |
| BSIM4 array load kernel | -13.92% | -4.63% (-8.80%, +8.01%) | -2.15% |
| BSIM4 diverse-mode load kernel | -12.25% | -4.52% (-4.88%, -3.72%) | +3.75% |
| BSIM4 array simulation | -8.61% | -2.95% (-3.46%, -2.70%) | -2.32% |
| BSIM4 diverse-mode simulation | -7.46% | -3.04% (-3.38%, -2.60%) | +2.39% |

The quiet diverse-mode load A/A cycle delta was -0.08% (interval -2.23%,
+0.74%). The 4700U diverse-mode load interval was +0.12% to +8.16%, so
the results do not establish an unconditional cycle improvement on both
hosts. Reduced retired work is consistent across the two hosts. Keep
the two isolated kernels and both full-deck cases in future scalar
performance comparisons; a different machine load or compiler layout
can change the cycle result. These measurements describe the archived
candidate, not every later integrated revision.

## Real Newton workspace ownership (#293)

The Newton driver retains current, next, correction RHS and factor scratch in
its execution workspace. Each successful iteration swaps the two solution
vectors; convergence transfers both vectors with the trial that was loaded at
the accepted iterate. Transient retries and continuation stages recycle consumed
vectors only after the last reader. A DC sweep owns one workspace across points,
including predicted-point retries and geometry-driven topology changes. Repeated
frequency-dependent bias and mixed-signal operating-point solves recycle the
same slots; a one-shot small-signal bias drops its DC scratch after use.
The retained primal/adjoint solve and
immutable LU snapshot interfaces accept caller-owned scratch and output, so
repeated right-hand sides need not allocate solution vectors.

A circuit's bound pattern still owns its mutable real/complex factor-frame
transaction: sequential analyses intentionally inherit that frame and its pivot
history. Independent optimizer sessions construct independent circuits and
caches. Immutable snapshots remain independent of subsequent refactors;
separating the topology from this transaction further requires evidence of
shared-pattern contention or copy-on-write costs, not just removal of a lock.

### Matched release allocation evidence

The measured production changes through `7ed5b664` were compared against
`f53dfcc7` on the same Ryzen 7 4700U host with the pinned 2026-11-23 nightly
and mandatory managed sccache. Both builds used the same deterministic
workloads, lockfile, release profile and CPU affinity. Allocation counting
used a separate benchmark-only allocator; native timing used the normal
allocator. All compared output point counts and bitwise plot checksums match.

| Workload | Allocations before | Allocations after | Allocated bytes before | Allocated bytes after |
| --- | ---: | ---: | ---: | ---: |
| 2,000 retained RHS, 32 unknowns | 2,000 | 0 | 512,000 | 0 |
| 2,000 retained RHS, 256 unknowns | 2,000 | 0 | 4,096,000 | 0 |
| 2,000 retained RHS, 1,024 unknowns | 2,000 | 0 | 16,384,000 | 0 |
| 2,000 coefficient refactors at each size | 2,000 | 0 | 16,000 × order | 0 |
| RC transient, 16 sections | 2,877 | 1,300 | 1,044,586 | 817,106 |
| RC transient, 64 sections | 3,246 | 1,669 | 3,747,720 | 2,913,520 |
| RC transient, 256 sections | 4,826 | 3,249 | 14,555,902 | 11,294,822 |
| BSIM3 nested DC | 3,025 | 2,344 | 394,282 | 338,250 |
| BSIM3 transient | 2,965 | 1,127 | 552,732 | 419,780 |
| BSIM4 transient | 1,315 | 614 | 505,970 | 392,362 |

The first three rows and the refactor row exclude initial storage growth.
Whole-circuit allocation counts include the complete analysis after circuit
construction; output collection, device and state preparation still allocate.

A separate rejected-step RC run on `428828a` exercised 100 analyses per
trial, with 30 accepted steps, two rejected steps and two breakpoints in every
analysis. Allocations dropped from 308 to 207 and allocated bytes from 19,074
to 16,074 per analysis. All six trial checksums were `3cf7c32dc7f82248`.

Five alternating native runs under `perf stat` gave median instruction counts
of 5.596 billion versus 5.621 billion for the combined linear/nonlinear/RC
workload, and 2.075 billion versus 2.094 billion for the candidate ensemble.
Median cycles were 1.738 versus 1.726 billion and 1.051 versus 1.024 billion,
respectively. Native wall times vary under concurrent host load; six reversed
pairs on both four-core groups did not reproduce an initial apparent large
ensemble slowdown. This is a demonstrated allocation reduction, not a claim
of a general throughput gain. The factor traversal, pivot policy and
floating-point equations are unchanged.

The harness, binary checksums, raw allocation and hardware-counter logs and
paired timing summaries are recorded in the
[issue #293 engineering log](https://app.notion.com/p/426f74be90208135b584d45aab4e8389).
The existing factor, Newton, DC continuation, transient rejection and
independent-candidate regression tests exercise cache isolation and acceptance
semantics.

## Instantaneous rank-reduction storage (#299)

The rank reducer keeps a reusable sparse accumulator with a column-to-slot
index and a compact filled-coefficient vector. Removing an entry swaps in the
last live coefficient and updates its index. The dense index is linear in the
column count; coefficient storage is linear in actual fill, not in the square
of the matrix dimension. Immutable pivot rows are stored in one contiguous
arena, sorted by column, and referenced by ranges. A reusable min-heap with
membership flags visits each pending pivot once in ascending ordinal order;
previously queued but cancelled pivots still incur the original work charge.

Higher Taylor degree, coefficient magnitude and greatest-column tie breaking
are unchanged. Each individual wide arithmetic operation, propagated error,
normalization, ascending-column back substitution and uncertainty bound is
unchanged. The existing 67,108,864-operation work budget, physical row
priority, gauge selection and outer mandatory equation checks remain intact.
No alternate dense solver, approximation or tolerance change is introduced.
The differential regression compares the exact pivot sequence, independent
rows, remaining budget, binary64 solution and uncertainty on 544 generated
systems with the original tree representation (digest `cefcb985a5d8faee`).

### Reproduction and measurements

Base `b7e7b6a296675fa2e9ee84604340bbfb483480fa`; identical benchmark test
sources in both builds. AMD Ryzen 7 4700U, x86-64 Linux, pinned nightly
2026-11-23, managed sccache, isolated generic release builds. All 18 rank
unit tests/benchmarks passed in each build. Use the complete test names:

~~~sh
cargo +nightly test --release --locked --lib analysis::initial::system::rank:: -- --include-ignored --nocapture
~~~

- `storage_tests::benchmark_rank_reduction_workloads`: cyclic 32/256-column
  sparse, 128-column intermediate fill and 64-column dense systems with
  redundant equations and exact solution one.
- `projected_tests::benchmark_high_index_rank_reduction`: derivative chains of
  depths 8, 32 and 60 (99, 1,155 and 3,843 columns), requiring only the initial
  coordinate prefix rather than inventing constraints on free high-order jets.
- `storage_tests::benchmark_near_dependent_rank_reduction`: 256 columns,
  binary-exact 2^-30 separations, row scales 2^-200 through 2^200, redundant
  equations and nonzero propagated uncertainty.

Run each release test executable under `perf stat -e instructions:u,cycles:u,task-clock`
with its exact test name, `--exact --ignored --nocapture`, and separately
under `valgrind --tool=dhat`. Three interleaved runs per variant, medians:

| Workload | Instructions before | Instructions after | CPU ms before | CPU ms after |
| --- | ---: | ---: | ---: | ---: |
| Sparse-to-dense | 28,578,516,344 | 24,652,212,104 | 4,281.53 | 3,133.32 |
| High-index | 412,398,360 | 259,175,173 | 81.72 | 41.94 |
| Near-dependent | 277,355,319 | 179,275,015 | 43.84 | 27.45 |

Process-wide DHAT measurements (including construction and test harness):

| Workload | Allocations before | Allocations after | Total bytes before | Total bytes after | Peak live bytes before | Peak live bytes after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sparse-to-dense | 309,211 | 14,231 | 94,210,184 | 24,521,065 | 450,886 | 399,623 |
| High-index | 252,304 | 6,354 | 76,917,424 | 34,343,105 | 2,442,082 | 883,342 |
| Near-dependent | 182,631 | 5,431 | 54,373,252 | 14,091,653 | 188,522 | 76,763 |

The complete reduction workload executes 13.7% fewer instructions in the
sparse-to-dense suite, 37.1% fewer in the high-index suite and 35.4% fewer in
the near-dependent suite. CPU task-clock speedups are 1.37x, 1.95x and 1.60x.
Sampling profiles show that B-tree operations disappear from the hot path;
wide arithmetic dominates remaining work. Host wall time was substantially
influenced by concurrent load, so the hardware counters and CPU time are the
comparison, not the DHAT elapsed times. These are rank-reduction workloads,
not entire transient analysis speedups.

## Measurements

Records contain workload, phase, operation count and elapsed nanoseconds.
Repeat steady-state phases three times; use medians per operation.

- Pattern creation, triplet assembly and bound element assembly are separate
  phases. Coefficient nonzero counts describe matrix sparsity (divide by n²).
- Fresh order/factor includes factor-frame construction; retained solve uses a
  factor snapshot with caller-owned scratch and output. The two NI solve phases exercise
  the same bound matrix with changed and then identical coefficients.
- FactorStorage records structural original handle creations, total stored LU
  entries, fill-in handle creations, translated/external order and logical
  numeric bytes. The fill ratio is factor_entries / original_entries
  (including structurally allocated zeroes). It is not heap allocation
  capacity, a count of nonzero values, or a process-wide memory measurement.
- FactorWork records actual order calls, searches, fixed-plan refactors,
  outcomes, and immediate zero-pivot retries. Retaining every existing pivot
  during threshold ordering counts an order attempt but no search. The
  complex phase sums producing-operation snapshots across frequencies and
  reports the observed storage range. Each successful independent snapshot
  solve is counted by the harness after the solve succeeds.
- Real NI measurements read the shared pattern's cumulative work before and
  after the timed pair of changed/identical coefficient solves. They assert
  exactly one numerical refactor and one exact-input hit per pair, plus two
  successful RHS solves and no additional order/search. The warmup and
  post-repeat records are cumulative within the pattern's cache epoch, so their
  difference isolates the measured pair work.
- Full-deck retained, streamed, bias and transient measurements report the
  final pattern cache epoch; an extended/replaced pattern starts a new epoch.
  Those records do not count discarded predecessor epochs, or independent
  snapshot RHS solves (including RF). They must not be interpreted as totals
  of all internal operations in an entire analysis.
- All telemetry reads occur outside the timed kernels. Counter definitions
  and snapshot/reset semantics are documented in [NATIVE_SOLVER.md](NATIVE_SOLVER.md).
  Workload timings and process-wide DHAT measures remain separate from
  numeric storage and work counters.
- Device load excludes solver time and uses the finalized circuit matrix and
  state history. Parse, elaboration, retained analysis, streamed analysis, and
  rawfile codec have separate measurements. Every retained and streaming trial
  gets a fresh circuit. Transient-specific runs report actual accepted/rejected
  work and do not reuse the prior trial's history.
- The independent parameter ensemble carries no earlier Newton seed or factor
  cache across jobs. The final cache epochs of independent jobs are summed,
  and the largest observed factor storage is reported separately. The sequential
  sweep is measured separately.

## Reproduction

Use pinned nightly and managed sccache. Compare generic and host-specific
release builds from the same revision, differing only in target CPU.
Run exclusively, with quiet and thermally stable hardware when possible,
alternating configurations. Record the revision, rustc -Vv, CPU model,
OS, target flags, compiler profile, host load, all trials and medians.

~~~sh
cargo +nightly test --locked --release --test solver_workloads_bench -- \
  --ignored --test-threads=1 --nocapture
cargo +nightly --config 'build.rustflags=["-C","target-cpu=native"]' \
  test --locked --release --test solver_workloads_bench -- \
  --ignored --test-threads=1 --nocapture
~~~

Use a dedicated scoped target root if artifacts must be retained. Never
disable sccache. Use an exact test name to isolate one workload for heap
or CPU profiling. Valgrind DHAT measures process allocation totals and peak
live bytes externally, without adding an allocator or unsafe Rust. On
x86-64 Linux, for example, with an existing dedicated scratch directory:

~~~sh
cargo +nightly \
  --config 'target.x86_64-unknown-linux-gnu.runner=["valgrind","--tool=dhat","--dhat-out-file=/absolute/scratch/mesh-%p.json"]' \
  test --locked --release --test solver_workloads_bench -- \
  sparse_mesh --exact --ignored --test-threads=1 --nocapture
~~~

DHAT totals include harness startup, construction, verification and all three
trials. Label them process totals, not per-kernel allocation counts. For fine
attribution, profile allocation stacks rather than subtract incomparable
executions. DHAT timings are not performance timings. Use generic binaries
under Valgrind if native instructions are unsupported. Remove scratch artifacts
after recording the results.

## Baseline record

Keep raw logs, compiler/host details and actual measurements with a revision.
Do not declare a measured baseline from source dimensions or estimated
complexity alone. The workload contract lives here; dated measurement records
belong in the issue/worklog.

- [2026-11-22 scalar reference](performance-baselines/2026-11-22.md):
  generic/native release timing, nine allocation profiles and numerical records.
- [2026-11-22 sparse factor telemetry](performance-baselines/2026-11-22-factor-telemetry.md): actual storage and work counters, release workload timings and numerical signatures.

## Active transient lifecycle bindings (#295)

Finalized topology binds only devices that implement convergence, acceptance,
truncation or delay capabilities. Prepared replacements can add or remove a
convergence hook. Delay histories use dense slots; validation scratch is reused,
and only validated updates are committed. Acceptance and breakpoint order and
rollback remain unchanged.

Reproduce the whole-path release workload with:

```sh
cargo +nightly test --release --locked --test companion_transient \
  benchmark_transient_lifecycle_workloads -- --exact --ignored --nocapture
```

Compare the identical benchmark at base `f53dfcc7b0189b35d36d8b5eb1bdbef44866162a`
and the lifecycle implementation, with the same compiler and managed build
cache. On a Ryzen 7 4700U, ten interleaved release runs per version pinned to the
same core gave the following median elapsed times. The benchmark hashes each
time/output-voltage sample and records actual accepted/rejected steps.

| Workload | Devices | Accepted / rejected | Digest (both versions) | Base ms | Bound ms |
| --- | ---: | ---: | --- | ---: | ---: |
| Inert passives | 1027 | 606 / 14 | `08f7b5faeba5286d` | 75.470 | 77.226 |
| Sparse active subset | 1033 | 615 / 19 | `334a517e68b78f17` | 85.627 | 85.988 |
| Dense delay lines (24) | 51 | 606 / 14 | `08f7b5faeba5286d` | 17.617 | 15.543 |
| Nonlinear | 69 | 615 / 19 | `334a517e68b78f17` | 7.638 | 7.444 |

Across the complete four-case test process, `perf stat` recorded median retired
user instructions of 2,368,739,811 versus 2,019,590,883 (14.7% fewer),
792,254,693 versus 788,744,834 cycles, and 198.755 versus 198.055 ms task-clock.
Aggregate elapsed throughput is essentially unchanged on this machine; the
clear wall-time improvement is concentrated in the dense-delay case. DHAT
recorded 205,957 versus 201,083 cumulative allocation blocks and 34,136,021
versus 26,513,384 cumulative bytes (22.3% fewer). The old per-step delay map
accounted for 3,044 blocks and 642,720 bytes; no such allocation remains.
Peak live allocation is essentially unchanged (3.17 MB).

The sparse-lifecycle unit test instruments the actual convergence, acceptance,
truncation and delay paths. For 262 devices and 122 accepted / 2 rejected
steps, convergence visits are 126, delay update visits 123, delay limit and
truncation visits 127 each, and inactive acceptance visits zero. The test also
checks topology rebinding and stale-history rejection. Additional tests cover
prepared replacement convergence capability changes and transactional rollback
with sparse delay ordinals.

Independent reference tests revealed an existing soft-recovery diode failure
(#310), reproduced bit-for-bit on the unmodified base and the candidate. The
reference test and tolerance are unmodified; seven other companion reference
comparisons and all other selected integration tests pass.

## Bound small-signal spectral assembly (#294)

AC, noise, S-parameter and distortion analyses bind the static and dynamic
operator contributions to sparse element handles once. Each numeric load retains
the original contribution order (including multiply-before-add dynamic groups),
reuses the complex coefficient arena and preserves the circuit's pivot policy.
New out-of-pattern stamps extend the analysis-local pattern; an unchanged
structure does not rebuild symbolic metadata. The AC RHS and solve storage are
reused. In mixed frequency-dependent systems, contiguous invariant device
blocks are retained in load order and only the dependent device laws are
reevaluated. A genuine `hertz` rebias still performs the full nonlinear solve
and small-signal load, retaining the real/dynamic operator and source arenas.
Pole-zero assembly shares device load dispatch but retains its separate pencil
semantics and statement provenance.

Reproduce the matched whole-analysis benchmark:

```sh
cargo +nightly test --release --locked --test spectral_sweep_bench \
  spectral_sweeps -- --exact --ignored --nocapture --test-threads=1
```

The identical benchmark on base `b0ac2cbfe90c0c3eed17c4357ebc7286720fa463`
and the workspace implementation (`0cb0df9e9b667f96aaef657e4e5892d087efa9fb`)
gave matching binary64 output digests on all twenty interleaved release runs
(ten per version, same compiler and cache, pinned to the same core of a
Ryzen 7 4700U). The benchmark hashes every emitted complex sample.

| Workload | Repeats | Rows per run | Digest (both versions) |
| --- | ---: | ---: | --- |
| 12×12 RC mesh | 3 | 401 | `4a32f0fea5ff5a79` |
| Frequency-dependent line with 96-section RC ladder | 3 | 401 | `c31bc94fbcb0b277` |
| Behavioral `hertz` rebias | 5 | 201 | `8cacabca8f2eb197` |
| Eight-port RC network | 3 | 121 | `0a01b01b51a2e0c9` |
| Small repeated RC candidate | 20 | 201 | `46eda9b513baab6a` |

Across the complete five-case test process, `perf stat` recorded median
1,704,035,118 versus 1,467,600,507 retired user instructions (13.9% fewer),
490,121,020 versus 403,170,136 cycles and 179.99 versus 142.79 ms task-clock
(20.7% less CPU time). DHAT recorded 199,789 versus 155,351 cumulative blocks
(22.2% fewer), 95,059,885 versus 27,308,758 cumulative bytes (71.3% fewer), and
1,700,992 versus 1,700,993 peak live bytes. These measurements include parsing,
elaboration, operating-point solves, sparse factors and output processing.
Other concurrent workloads make individual wall-clock observations noisy;
the instruction and allocation counts are the reproducible work witnesses.

Dedicated tests compare exact grouped arithmetic, signed zero, pattern
extension and numeric refresh to independent one-shot assembly. A mixed
line/diode/inductor circuit verifies both exact operator/solution equality and
that only the frequency-dependent line reloads on later frequencies. HFET1
and MESA frequency-dependent device laws are independently exercised across
their conductance transitions; a frequency-dependent model must not be
classified as an invariant stamp block.

## Indexed sparse pivot ordering (#303)

The Markowitz search keeps its original candidate priority, numerical
thresholds and tie handling. The product summary index skips inactive ranges
and impossible diagonal candidates. Ordering scratch maintains the last
eliminated element of every row and column, including already-eliminated
factor lists. This lets exchanges, column-magnitude scans and fill insertion
start at the active suffix instead of revisiting linked prefixes. Restarting
ordering after a retained prefix reconstructs the boundaries from the current
topology; fixed-order factor and solve plans are unchanged.

Matched release measurements on Ryzen 7 4700U, pinned to CPU 3, compared
base `2b429e5dd64a64c3cad7a2e418567bd9bea418be` with
`1bc04ef7040d13a34a645eee6f39a790fc6229c6` (seven interleaved runs for
mesh/ladder, eleven for manufactured matrices). Median fresh order/factor:

| Workload | Baseline | Indexed boundaries | Fill entries |
| --- | ---: | ---: | ---: |
| 32×32 mesh | 32.116 ms | 16.690 ms | 19,300 |
| Random nonsymmetric, 256 | 32.696 ms | 24.209 ms | 11,074 |
| Scaled nonsymmetric, 256 | 25.714 ms | 18.328 ms | 9,873 |
| Irregular indefinite MNA, 512 | 0.767 ms | 0.747 ms | 368 |
| Ladder, 1024 | 0.23445 ms | 0.23482 ms | 0 |
| Tiny, 8 | 13.021 µs | 13.016 µs | 14 |

Manufactured workload digests, forward and scaled-residual maxima, fill
counts and factor work counts are identical. The scaled workload explicitly
uses relative pivot tolerance 0.1 to qualify the ill-conditioned case; the
solver's default tolerance is unchanged. The full mesh process retired 6.509
billion versus 5.649 billion instructions, with median task-clock 1780 versus
1119 ms. The manufactured process retired 2.977 versus 2.604 billion
instructions and used 654 versus 493 ms task-clock.

Seven additional interleaved pairs isolate 1024 fixed-order refactorizations
and 8192 retained solves on a 32×32 conductance mesh (18,504 fill entries).
The median retired instruction counts are 8,761,509,615 versus 8,750,214,256
for refactor and 10,475,328,391 versus 10,463,980,662 for solve (within 0.13%).
Scaled residuals and solution digests are identical; wall timing varies with
concurrent workloads. This isolates the unchanged numeric kernels from the
improved initial ordering path.

Reproduce the matrix cases with `cargo +nightly test --release --locked
--test pivot_ordering_bench -- --ignored --nocapture --test-threads=1` and
`cargo +nightly test --release --locked --test solver_workloads_bench
sparse_mesh -- --exact --ignored --nocapture --test-threads=1`. For isolated
phases run `fixed_refactor_phase` or `retained_solve_phase` in the former
target individually with `perf stat -e instructions:u,cycles:u,task-clock`.

## Finalized device-load binding (#296)

A checked state-window lending contract validates the trial's topology,
accepted revision and length once at the load boundary, detaching writable
trial storage once. Prepared batch linearization can revisit ordinals in any
order without a second identity check or a second ownership check. Accepted
history remains shared; each local slot is translated only when it is read.
Empty ranges retain load phase, convergence reporting and delay history but
do not slice accepted, previous or carried vectors. The checked isolated
window API uses the same slot semantics. Controls and branch ranges are
already finalized; no second fixed-stamp trace is needed. The MNA node map
uses a niche-encoded row index (one machine word, including ground), and an
effective ordinal overlay avoids binary searches during device loads. The
overlay retains capacity across context changes and clears old replaced
ordinals before publishing new ones.

The `load_binding_bench` target measures complete retained loads at fixed
physical biases, including matrix and RHS clearing, native and prepared
kernel evaluation, ordered stamping and trial-state writes, but excluding
factorization and solves. The seven accepted state ages are initialized by a
physical DC load; Gear-6 cases additionally consume six preceding integration
steps. The sparse overlay sweep alternates replaced ordinals and the empty
base view. All benchmark digests cover matrix coefficients, RHS and trial
values. The state and fixed-stamp regression tests separately exercise
rollback, stale trials, out-of-order tile visits and every overlay transition.

Five interleaved release pairs per workload (CPU 3, Ryzen 7 4700U) compare
base `7c79d2d` with `8ab216a`, using the same benchmark source in both.
Median retired user instructions and task-clock:

| Workload | Baseline instructions | Bound instructions | Baseline CPU ms | Bound CPU ms |
| --- | ---: | ---: | ---: | ---: |
| Passive | 1,433,122,277 | 932,280,243 | 194.27 | 152.37 |
| Sparse overlay | 1,472,208,134 | 941,023,036 | 195.46 | 148.57 |
| Changing overlay | 1,459,414,662 | 942,733,520 | 200.26 | 141.57 |
| Native diode DC | 354,353,086 | 293,271,075 | 58.55 | 54.46 |
| Native diode Gear-6 | 442,650,403 | 382,647,663 | 73.75 | 68.30 |
| Prepared diode DC | 867,249,974 | 757,034,344 | 123.22 | 101.37 |
| Prepared diode Gear-6 | 1,138,752,828 | 1,034,616,230 | 147.10 | 128.27 |
| BSIM3 DC | 1,484,844,912 | 1,455,162,836 | 278.29 | 286.17 |
| BSIM3 Gear-6 | 1,700,818,739 | 1,672,115,688 | 304.42 | 309.07 |

All nine coefficient/RHS/state digests are bit-identical. Instructions fall
by 1.7–36.1%; BSIM3 DC/Gear CPU time is 2.8%/1.5% higher on these busy-host
runs, with cycles -1.37%/+0.80%. Independent sampling identifies physical
point validation and charge evaluation as substantial BSIM costs; no model
arithmetic was changed. Wall-clock elapsed time varies strongly with other
host workloads and is not a reproducible speedup witness here.

For the 1,058-device passive load with seven accepted ages, the old path
opened 1,058 checked windows and constructed 7,406 accepted slices per load;
the new path checks the trial and detaches storage once and never constructs
an eager per-device array of history slices. Device-local slot bounds,
phase, previous/carry values, and patch isolation remain checked. For the
changing-overlay workload, DHAT cumulative bytes/blocks were
8,670,190 / 102,453 versus 8,662,303 / 102,454, with peak live bytes
3,654,675 versus 3,646,484. The one additional allocation is bounded by the
first overlay binding; its capacity is reused across transitions. This is a
lookup and state-window improvement, not an allocation-count optimization.

Reproduce all workloads with `cargo +nightly test --release --locked --test
load_binding_bench -- --ignored --nocapture --test-threads=1`. For isolated
work, select a single test name with `--exact --ignored --nocapture` under
`perf stat -e instructions:u,cycles:u,task-clock` or DHAT.

## Dependency-scoped physical preparation (#297)

Preparation identity is separate from the complete validated numeric load
context. In-tree devices declare the scalar fields their setters, immutable
preparation and coupling queries consume; external device implementations
conservatively depend on every field unless they opt in. Override identity
includes topology, ordered typed setters and exact floating-point bits.
A change outside the union of preparation dependencies updates the validated
load context without recreating recipes or rebinding physical tiles.
On an actual preparation transition, unchanged prepared views remain owned
by their existing tiles, and changed lanes and thermal row offsets are staged
before publication. Candidate setter groups retain the relative setter order
within each device and produce the ordinal-sorted overlay directly; unrelated
devices no longer require a tree node per setter to assemble that overlay.
The prepared point retains the accepted ordered setter identities. A proposed
candidate walks both ordinal streams and transfers unchanged native and
prepared recipes only after validation and physical transactions succeed;
removed sites revert to the original recipe. Equal baseline recipes reuse
the original physical seed on first binding. An unchanged candidate does
not execute its setters again, and a single changed setter group stages
only that group even when all other sites are present in the candidate.

The matched release whole-load experiment compared `744975f` with the
implementation through `b3ff262` (129 identical two-terminal prepared
conductance kernels, three 3,000-load rounds per workload, median time,
prebound matrix and history, pinned nightly and managed compiler cache).
Each load checked the exact stamped conductance and counted kernel preparation
calls; all preparation counts agreed with the baseline.

| Workload | Baseline µs/load | Candidate µs/load | Kernel preparations per workload |
| --- | ---: | ---: | ---: |
| Steady | 41.781 | 42.883 | 129 |
| Frequency | 335.836 | 35.179 | 129 |
| Source continuation factor | 231.524 | 33.632 | 129 |
| Single changing lane | 185.895 | 111.095 | 9,129 |
| Alternating circuit ambient | 296.272 | 318.542 | 1,161,128 |

Across the complete experiment, DHAT counted 56,984,815 allocated blocks
and 5,867,371,859 cumulative allocated bytes before, versus 14,671,517
blocks and 1,564,625,996 bytes afterward. These are aggregate allocation
counts, not memory residency or production-wide performance predictions.
Peak live bytes were 518,363 and 512,156 respectively. Full ambient changes
still legitimately prepare the physical lanes; their measured whole-load
throughput did not improve. The experiment predates the subsequent grouped
setter staging change, so it does not quantify that change.

A second matched release experiment isolates setter-group retention
(`f209f84` versus `626f686`, same producer revision). Every candidate contains
129 shuffled typed setter sites; each workload commits and loads 3,000
candidates, in three rounds of 1,000. Four diagonal conductances are checked
bit-exactly on every load. Both binaries ran in ABBA order on CPU 5 of the
same shared host. The ranges below are the two run-level measurements of
whole candidate commit plus load; the host was busy with other builds.

| Workload | Before, µs/point | After, µs/point | Setter executions before → after |
| --- | ---: | ---: | ---: |
| Identical candidate | 204.211–291.159 | 54.420–56.988 | 387,000 → 0 |
| Single changing site | 168.382–202.782 | 61.054–66.915 | 387,000 → 3,000 |
| All sites changing | 251.239–264.618 | 297.577–354.331 | 387,000 → 387,000 |

Physical preparations agree in both revisions: 129, 3,129 and 387,129
respectively. The full-change workload shows an observed regression rather
than an improvement; the retention mechanism cannot skip setters in that
case. These measurements do not establish a universal speedup.

DHAT for those three dense-candidate workloads reported 17,285,826 blocks
and 1,719,282,416 cumulative bytes before, and 8,813,829 blocks and
1,010,655,513 bytes after. Peak live bytes were 518,504 and 529,857.
The retained-group revision still constructed a second run-local device
for every changed setter recipe: that allocation site accounted for
390,000 boxes and 302,640,000 bytes, before their subsidiary scratch
allocations. The direct recipe-binding interface separates construction
of independent scratch from binding an unpublished recipe to a context.
Setter-created recipes now bind in place; initial and regrouped recipes
clone only when they have no independently owned candidate. A published
physical owner cannot be rebound through this interface. The baseline
seed and previous singleton data are used only for exactly matching
physical values. The dense regression checks one new recipe copy for a
single changed setter and 129 copies for the first 129-site candidate.

The direct-binding revision was measured again against the grouped-setter
baseline after both were reconciled to `b387155` (`019f616` versus `034a027`).
The same 129-site fixture ran four paired repetitions per revision (ABBA twice
on CPU 5), with all exact stamp, changed-lane and physical-prepare counts
unchanged. These are medians of the four whole commit-plus-load measurements:

| Workload | Before, µs/point | Direct binding, µs/point | Speed ratio |
| --- | ---: | ---: | ---: |
| Identical | 331.444 | 92.131 | 3.60× |
| Single changing site | 278.072 | 140.853 | 1.97× |
| All sites changing | 312.091 | 338.479 | 0.92× |

The full-change commit-only medians were 259.898 and 265.688 µs (2.2% higher).
Whole-load ranges were 293.997–883.058 and 268.549–401.896 µs on the heavily
contended host. Thus full-change overhead is smaller in this experiment,
but the measurement does not establish a speedup or eliminate the observed
regression. A changed recipe allocates only once, verified by the focused
construction counter; the earlier DHAT profile is not a measurement of
this final revision.

Native OSDI setup shares this transaction boundary. Its immutable session key
includes the circuit and nominal temperatures, configured junction gmin
and relative tolerance. Continuation gmin, source factor, frequency and
other numeric load inputs remain dynamic. An unchanged session group keeps
its existing device objects and batch plan; fresh setup and topology checks
complete before any accepted prepared lane is rebound. Independent live
runs own independent sessions. Circuits without native OSDI bindings skip
the session staging path entirely.

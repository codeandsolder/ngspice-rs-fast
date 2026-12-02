# Independent native logic reference

Synthetic public circuits evaluated with ngspice 47 and the public producer's
`runtime/logic-xspice` C code model module at producer revision
`46cb5924387c5ed92cb03376453bd6140103f282`. The Rust implementation does
not load or link this module. Reference traces use a maximum step of 1 ns.

- `matrix.cir`: operations 0–6, both initial latch states and inversion
  settings, common-mode differential inputs, independent/inverted rails,
  10 ohm series resistance and 100 ohm load. 308 settled values and 83
  physical transitions. Crossing threshold is the midpoint of the two
  loaded rail voltages.
- `pulse.cir`: short and long pulses through inertial and transport models;
  independent reset-dominant latch with 1 us RC feedback. The sampled
  capacitor voltage tests the continuous analog state, not just output bits.

To regenerate, build the public producer's module using its documented
`runtime/logic-xspice/build.sh` against a configured XSPICE-enabled ngspice
source tree, using the managed compiler wrapper. In a separate scratch
working directory, add `codemodel /absolute/path/to/module.cm` to
`.spiceinit`. Copy the fixture deck, remove the final `.end`, append a
control block containing `set numdgt=17`, `set wr_singlescale`,
`tran 1n 9u 0 1n`, and `wrdata matrix.dat` followed by all 28 output vectors
`v(g000)` through `v(g611)` in operation, initial state, inversion order.
Terminate the block with `quit`, `.endc`, `.end` and run `ngspice -b` on
that deck. For `pulse.cir`, use `tran 1n 8u 0 1n` and
`wrdata pulse.dat v(o1) v(o2) v(fb) v(cap)` instead.
The CSV level rows are actual reference samples nearest the nominal times
0, 0.5, 1.5, 2.5, ..., 8.5, 9 us (matrix) and 0, 0.5, 1.3, 1.6, 2,
2.3, 2.7, 3.5, 4.2, 4.6, 5.5, 6.2, 7, 8 us (pulse). The transition
rows are the first reference samples on the opposite side of the midpoint
(2.113636363636364 V for matrix, 2.5 V for pulse). No interpolation or
smoothing of reference transitions. The native tests compare the same
settled values, direction, number and timing of edges.


The sequential matrix adds 22 configurations spanning operations 7–16 with
zero delay and transport delay, plus positive inertial delay for transparent
latches. It uses the same ngspice-47 reference and 1 ns maximum timestep,
with a 7 us stop time and 2.5 V transition midpoint. The sampled columns are
named in the CSV headers/rows; nominal times are 0, 0.5, 1.3, 1.95, 2.4,
3.3, 3.95, 4.4, 5.3, 5.95, 6.4 and 7 us. 264 sampled levels and 53
transitions. The producer's positive-inertial-delay clocked models currently
lose captured events (ngspice-rs-preprocess #78); native positive-inertial
clocked timing is tested independently against the specified edge and
propagation time, not against that known defective oracle.

### Explicit pulse qualification

`pulse-qualification.cir` is a synthetic PSpice 9.1 input deck using
a digital STIM source and UGATE/ UIO declarations. `pulse-qualification.csv`
contains all 221 half-nanosecond observations extracted from the completed
vendor transient listing (0–110 ns). Columns preserve 0/1/R/F/X without
projecting the directional pulse symbols to X. The deck exercises a 2 ns
rejection threshold and a 4 ns propagation deadline, threshold and
deadline equality, zero rejection threshold, inversion, and a 1 ns
asymmetric return delay. The native regression uses the same timing
units and checks all four output columns against the guarded executor.

### Independent positive/negative edge enables

The synthetic PSpice 9.1 decks `dual_edge_enables.cir` and
`dual_edge_disabled.cir` exercise DFFDE with independent POSENA/NEGENA.
The CSV files record all 111 and 71 integer-nanosecond observations
respectively (preset/clear columns follow the explicit STIM declarations).
Each compares Q against a second device with timing checks disabled.
The diagnostic CSV files transcribe the vendor warning time, relevant
zero-based native input index, required interval and observed interval:
16 warnings in the enabled case and five setup-only warnings in the
disabled case. The latter also tests asynchronous-clear suppression.

### Gated SR conflict storage

The two synthetic PSpice 9.1 SRFF decks, `gated_sr.cir` and
`gated_sr_conflicts.cir`, use independent rising/falling data (2/3 ns),
gate (4/5 ns) and asynchronous (6/7 ns) paths. Their CSV files preserve
all 101 and 161 integer-nanosecond observations. Both Q and Qbar are
measured: simultaneous S/R can force both high, gate closure or
simultaneous release then makes both unknown. Both asserted preset/clear
similarly force both high; the state retained on simultaneous release
is unknown. Release of a single control with the other asserted
selects the valid set/reset state. Independent physical outputs have
their own directional delays.

`dual_jk_conflicts.cir` adds 171 samples of JKFFDE with independently
enabled positive/negative captures, hold/set/reset/toggle behavior,
independent complementary output paths, and simultaneous asynchronous
preset/clear conflict and release. It uses clock paths of 2/3 ns and
asynchronous paths of 4/5 ns.

### Clocked physical analog/digital interface

The synthetic PSpice 9.1 decks `explicit-interface-clock-1.cir` and
`explicit-interface-clock-3.cir` use explicit DOUTPUT, UGATE and DINPUT
declarations, a 1 GHz base digital clock, unit and three-tick receiver
sampling periods, and separate destination-specific resistance slews.
The second case exercises fractional continuous durations (2.25, 3.125,
0.75, 1.25, 1.5 and 1 ns) without quantizing them to the digital lattice.
Each includes a 30 kohm / 2 pF independent input load, two output
resistance branches with 1 pF / 2 pF storage and a 1 kohm output load.

The CSVs preserve the original eight-digit PSpice transient observations:
501 requested points on the 0.1 ns grid plus the additional vendor
terminal point at 50.000001 ns. Both use a 0.05 ps reference maximum step.
The native source-neutral circuit is constructed directly from the
physical parameters. A 1 ps native maximum step is sufficient: the unit
stride native 1/0.1 ps refinement changed the output by at most 6.2 uV;
the independent vendor 0.1/0.05 ps refinement changed it by 0.689 mV.
The new test checks all requested output samples, prohibits spurious
sub-femtosecond steps in these particular decks, and independently checks
analytic input RC current on all open PWL segments. At the four ideal
PWL slope discontinuities, it retains both one-sided current bounds and
the actual reference observations rather than assuming a unique derivative.

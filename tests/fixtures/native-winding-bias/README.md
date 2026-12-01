# Independent measured winding and loss witnesses

QSPICE64 build Nov 29 2026 12:14:05, independently authored synthetic
circuits executed on December 1, 2026. Data are unmodified scalar values
extracted from the ASCII raw result tables, not outputs of the native
implementation. Every table is complete for the selected analyses except
the intentionally sampled positive-time transient trajectories.

- **controls.csv**: 24 runs; M=.5/2, Rser=-1m/0/1m, GMIN=1m/1u;
  Vdrive p 0 DC 1m AC 1, Ldut p 0 1m with explicit Rpar=0,
  Btest sense 0 V=I(Ldut)*I(Ldut), Rload sense 0 1. OP and AC at
  100/200/300 Hz. The squared-current output forces actual finite DC
  bias to enter AC linearization, even when the perturbation sees an
  ideal winding.
- **coupled.csv**: 24 runs; M=.5/2, primary Rser=-1m/0/1m, primary 1mH,
  secondary 4mH with zero Rser, both explicit Rpar=0; ideal 1mV DC /
  1V AC source across primary, K=.6, secondary resistor 5 ohms, GMIN=1m.
  OP, AC at 100/200/300 Hz, and non-UIC/UIC 2us transient with a 1ns
  maximum step, RELTOL=1e-8, ABSTOL=1e-12 A, VNTOL=1e-10 V.
  For each transient, selected actual samples nearest 0.1/0.5/1/1.5/2us,
  plus the source simulator's synthetic UIC zero-time sample. The latter
  is a backward-Euler step of 0.1 ns (one tenth of the maximum step),
  verified independently from both flux equations. Native UIC trajectories
  start from physical zero current; compare subsequent samples at recorded
  time plus this established startup step. Direct Taylor expansion of the
  coupled ODE at these physical times matches all measured UIC currents to
  within 8e-16 A. Non-UIC timestamps are unchanged.
- **thermal.csv**: 64 runs; C=+/-1uF or L=+/-1mH, M=.5/2,
  Rser=+/-17 ohms, Rpar=+/-113 ohms, TEMP=-40/77 C;
  Vdrive source 0 DC 1 AC 1, Rsrc source p 2, ambient 27 C,
  .noise V(p) Vdrive lin 3 100 300. For C, shunt is across storage,
  before series loss; for L, shunt spans external terminals.
  The reference reports squared output/input noise density (not
  amplitude). These raw values agree with independent Johnson
  transfer equations using the exact SI k=1.380649e-23 to binary64
  rounding. Native noise uses its existing historical k=1.38064852e-23;
  compare power after this known constant conversion, not a fitted
  gain or a change to the physical network.

No vendor-specific defaults are encoded in native solver code. The tests
explicitly bind each of the measured source-neutral physical policies.

# Independent finite transformer witnesses

Measured with QSPICE64 build Nov 29 2026 12:14:05, from independently authored
circuits rather than this implementation. The recorded voltages and currents
are decoded directly from binary transient/AC results (binary64 real samples,
complex AC values after the real frequency coordinate). The generic kernel
uses the explicit physical coefficients in the fixtures, not source defaults.

* combined-ac.tsv: 2, 3, 5 and 8 windings with signed unequal absolute turns.
  Independently imposed differential and common-mode voltages, 12 frequencies
  per case. All linear parasitics combined, including the externally connected
  positive-terminal insulation star. Currents are positive into the transformer
  positive terminals; common current enters each negative-terminal reference
  voltage source's load. Adjacent normalized-voltage edge resistance is
  1e-9/(windings-1) ohm, each winding's differential shunt is 1e-9 S.
* saturation-ac.tsv: four independent flux laws, six signed DC biases for
  each, three AC frequencies. Turns 1,-2, no external parasitics. Unit AC
  current into primary, secondary open except the finite core's own shunt.
* flux-transient.tsv: three flux laws under the independent voltage forcing
  PWL(0 0 100u 1 1.1m 1 1.3m -1 2.3m -1 2.4m 0 3m 0), same
  winding arrangement, no extra parasitics. Retains every 40th raw native
  point and final sample at exact adaptive times, native ceiling 0.5 us,
  reltol=1e-8, abstol=1e-11, vntol=1e-9.

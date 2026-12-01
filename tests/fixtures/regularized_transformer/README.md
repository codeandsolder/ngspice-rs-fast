# Independent finite transformer terminal fixtures

These tables contain terminal voltages and currents measured by QSPICE64
(build 2026-11-29 12:14:05) executing independently authored circuits.
No vendor implementation is included. `loaded.tsv` is a two-winding
transformer driven at 3 V, with a resistive secondary load, signed currents
entering both positive terminals. The absolute turns and load vary across
four and six decades respectively. `driven.tsv` contains independent voltage
forcing on each winding (including nonzero common-mode biases); the winding
count varies from 2 to 17, and the turns are unequal, signed integers.

The observed source law has an adjacent turns-normalized edge resistance
of 1e-9/(count-1) ohms and a 1e-9 S differential shunt at every winding.
These are explicit inputs to the source-neutral finite device, not solver
constants. The loaded tables exercise the small-resistance constraint
limit without large cancelling nodal conductances. The driven tables test
all winding currents and common-mode isolation independently of ideal ratio
constraints. No noise or optional magnetic model is inferred from them.

`noise.tsv` contains independent vendor input- and output-referred PSDs
for six two-winding configurations, with temperatures from -40 to 125 °C,
signed and different absolute turns, and 1 ohm to 1 Gohm load resistance.
The predicted equilibrium thermal noise of the finite edge and winding
shunts matches the measured total PSD to floating-point rounding; the
native tests use the shared C-compatible Boltzmann constant rather than
introducing a source-specific temperature constant.

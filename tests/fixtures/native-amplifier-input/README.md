# Native amplifier input-current noise witnesses

QSPICE64 build Nov 29 2026 12:14:05, independently authored synthetic
forced-terminal experiments run on December 1, 2026. Data extracted from
the original binary raw tables (not from the independent analytical
comparison), verified against the producer's parsed observations.

The source experiments use forced ideal voltage sources on the two primary
inputs, both supply rails, and the output. A current-controlled voltage
measurement sums or differences selected source currents. Only cases with
input-current noise (IN, INK, INF) and no input-referred voltage noise EN are
selected: 28 direct spectra and 60 covariance spectra. All selected
frequency samples are retained. The source family and case numbers identify
the original archive; the dynamic FT parameter and output-driver settings
do not change these input/rail injection coordinates.

The solver test independently builds forced terminal sources and the
native spectral input-current component, with unit-gain measurement
reference voltage so the output spectrum remains measurable even where
the deterministic short-circuit current gain vanishes. It compares
squared native output amplitudes with the measured PSDs. The source
simulator's frequency grid is retained exactly (individual frequencies),
rather than treating a difference in sweep conventions as a physical error.

No implementation details or model code from a proprietary simulator are
included; the fixture contains only independently measured scalar data.

## Physical input AC witnesses

`input-ac.csv` retains all 54 complex-frequency samples of 55 successful
forced-terminal reference sweeps (2,970 points, 14,850 complex terminal
current observations), selected from `multgm-ft`, `opamp-phase-caps`, and
`opamp-coupled`. The current columns are the original binary raw-table
values, not predictions. The material columns contain the independently
characterized physical input network: CAPINCM/4 per rail, CAPINNM minus
CAPINCM/4 between input nodes, positive FT pole capacitance, and the
normalized phase angular-frequency scale. The phase scale is calculated
from the measured natural Miller phase and requested phase margin using
the already characterized cubic transfer (not fitted to each AC point).

The MULTGMAMP sweeps cover every input, rail and output excitation basis
and both transconductance polarities. Five invalid capacitance cases
(CAPINNM < CAPINCM/4) have no reference spectra. The RROPAMP sweeps cover
both differential input excitation bases; supply and output excitations
are intentionally not used to infer an unqualified active-driver
common-mode response. The test re-embeds the observed native sense
differential using the independently qualified linear short-circuit
Miller gain or MULTGMAMP transconductance. It removes the active-driver
rail contribution and known leakage before comparing the native physical
rail currents. This is input-network qualification, not an implementation
or test of the nonlinear amplifier core. The relative tolerance accounts
for the independently measured phase-model residual (< 3e-8 relative);
the small absolute tolerance also covers cancellation of measured terminal
currents with large, nearly equal opposing components.

## Equivalent input-voltage noise witnesses

`input-voltage-noise.csv` retains 504 original PSD values from 36
reference circuits with only EN/ENK active and a fixed characterized
linear stage bias. The four MULTGMAMP settings include FT with and without
physical input capacitances: the equivalent voltage noise follows the
unloaded intrinsic FT pole, whereas the deterministic input path includes
the capacitance matrix. The five RROPAMP settings include no filter,
phase alone and phase with FT/physical input capacitances. Its equivalent
voltage noise follows the physically loaded input network and injects
current at the Miller node rather than exciting the input rail network.

The test evaluates the shared native spectral input projection and
white/flicker generator, then applies the independently characterized
linear short-circuit observation transfer. Phase-compensated RROPAMP
uses a single coherent command generator with both physical supply
returns. Its two signed return weights are the first-stage branch
command derivatives, multiplied by the same complex input response.
Uncompensated RROPAMP and MULTGMAMP retain the ground-referenced
command generator. The phase-active symmetric zero-differential
stage therefore has equal rail-return weights and, under full
compliance, each rail PSD is one quarter of the output PSD.

`input-voltage-noise-rescaled.csv` retains 1,596 original PSD values
from independent repeats of all six phase-filtered supply measurements
at 19 ideal current-to-voltage observation gains (10^-9 to 10^9, one
per decade). Each measurement observes the identical forced-terminal
circuit; only the ideal measurement gain changes. Normalize each PSD
by the square of that gain. The original unit-gain values are retained
in the first fixture and must belong to the independently measured
interval. The acceptance tolerance remains 1e-7 relative plus
1e-55 A²/Hz absolute, applied to the measured interval where repeats
exist. This accounts for demonstrated cancellation in the reference
at tiny rail-noise powers, rather than a fitted tolerance or omitted
frequencies. At 100 MHz the phase-and-buffer case's normalized rail
PSD varies with observation gain while its output PSD is invariant.
All 504 original observations participate.

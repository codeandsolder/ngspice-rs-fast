# Directional phase timing reference

Measured output conductance fractions from independent QSPICE transient runs
(2026-11-29 build). Each run uses a 5 V supply (except the supply-interruption
cases), a forced 0.4 V output, 11 ohm source resistance, 37 ohm sink resistance,
2.3 transition impedance multiplier, 1 us rise, 2 us fall, and 1 ps event
localization tolerance. For each sample the fraction is the upper branch
conductance divided by the sum of both branch conductances, inferred from
the measured supply currents and actual rail drops. The complementary runs
use the same timing parameters and force the complementary port instead.

Input PWL crosses the midpoint at 1.005, 1.405, 1.705, and 4.005 us in the
interrupted case; there is no propagation delay. The delay case crosses at
1.005, 1.205, 3.005, and 5.005 us. The asymmetric case crosses at 1.005 and
3.005 us. Both delayed cases use 0.5 us rising and 0.8 us falling propagation.
The short pulse in the delay case is canceled. The power case holds the
input high and ramps supply from 5 V to 1 V over 1–2 us, then from 1 V to
5 V over 4–5 us, with a 3 V undervoltage threshold and zero propagation
delay. It starts high and restarts its rising ramp at reenable.

The table contains the selected live-phase samples from all eight runs.
Disabled-output conductance is a separate material property, not a phase:
those samples and the power threshold localization interval are excluded
from this timing-only fixture. The 1e-6 fraction comparison tolerance is
derived from the written 1 ps event tolerance times the maximum full-scale
slew rate (1e6/s), not from a fit to output data.

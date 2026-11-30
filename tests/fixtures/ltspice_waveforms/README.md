# Independent prepared-waveform witnesses

Measured with LTspice 24.0.12 (Windows), using the included input deck and
Gear integration, `plotwinsize=0`, `numdgt=15`. The TSV has the unmodified
decoded binary64 values from 139 of the transient samples: first 14,
every 13th source row, windows around the key edges and the final row.
Columns: time, V(a), V(b), V(c), V(d), V(e), V(f), V(g), V(h), V(i).
The 1-ohm load makes V(c) equal to the independent pulse current.

The companion trapezoidal runs smooth the resistor voltage around the
fractional-count current-source cutoff, whereas Gear and direct voltage
source witnesses exhibit the hard transition. Use Gear here to avoid
qualifying the reference program's output processing as a source law.
At a negative-frequency finite sine's startup release, LTspice records
the left landing value at the exact release time. The solver explicitly
represents both external limits, with prepared transient startup using
the physical right limit. The witness test compares the recorded left
value at the two exact landing samples and the actual law everywhere else.

The solver test removes only the vendor raw-output formatting options
`plotwinsize` and `numdgt`; these do not alter circuit forcing.

`trigger-nonlinear.tsv`: LTspice 24.0.12 independent reference, same deck as
`triggered_sources_localize_nonlinear_control_and_restart_in_accepted_history`.
Columns: maximum timestep, time (s), V(vout), V(iout), I(Iload), I(Vdrive).
Each of three caps has 17 samples, away from discontinuous falling edges.
The current source is autonomous even with a TRIGGER suffix. The voltage
source resets on falling control and restarts on rising control. Vendor
onset time is quantized by the integration steps; the exact physical root
is the step-size-independent limit. All traces were generated with the
native vendor executable, not the solver being tested.

`trigger-storage.tsv`: LTspice 24.0.12 reference for the nonlinear storage
deck in `triggered_nonlinear_storage_matches_independent_reference`, using
a 100 ns integration ceiling and 17 samples away from the trigger edges.
Columns: time (s), V(drive), V(load), I(C1), I(Vdrive). The falling edge
resets the driving waveform, not capacitor charge. The nonlinear load
and its current distinguish a correct restart from a converged but
incorrect implicit integration root.

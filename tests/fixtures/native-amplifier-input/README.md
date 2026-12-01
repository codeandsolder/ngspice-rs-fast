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

# Complete native Miller-amplifier AC witnesses

All 25 independent QSPICE64 reference sweeps (120 samples each), measured
on the November 29, 2026 reference build. The decks use forced 5 V/0 V
supplies, midrail bias on both inputs, and either a resistive load to
midrail, a voltage follower, a forced output with differential excitation,
or a forced output excitation. Values in material.tsv are the independently
characterized physical stage coefficients for each original parameter set;
they are not fitted to individual frequency observations. Material is
explicitly passed into the source-independent graph binder.

The original reference data includes all measured complex output and rail
currents, with "-" for an unobserved forcing-source current. Frequency
values are retained exactly (the final sample replaces the nominal
second-to-last logarithmic interval endpoint in the original sweep).

SHA256: ac.tsv 86ad0bf3d7eb81d3919cbf944ad67d9edf98bd4992347bb4a9fe6e051482c627
SHA256: material.tsv 5a8b6db77b58718d4702be2eb29c9f68fb4b5190320ef7b870ac4268cedea5e5

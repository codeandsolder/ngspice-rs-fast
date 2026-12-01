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
SHA256: material.tsv 8f3f20928737244eddc826fe925d4938271e7ca9a49e12dd0b60f2cef402de0e


The equilibrium-command fixture ic.tsv retains 32 OP and 192 AC points
from 128 additional independent decks. Each family, both signed gain
orientations, explicit zero/nonzero IC, absent/present multiplier, and
enabled/disabled conditions were measured. The AC perturbation bases are
input, multiplier and output. All use midrail forced output, +/-0.1 V
command bounds relative to that output and a 0.2 V multiplier offset.
The actual equilibrium override and live AC tangents are independent.

SHA256: ic.tsv 01f0fa0222a2c61c55c3a347428729c532b844e8e31700d21552582f5c32774d

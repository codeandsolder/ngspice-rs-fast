# Native BSIM3 v3.0 independent circuit witnesses

The TSV contains operating-point drain voltage and supply current, complex
1 MHz gate-to-drain gain, and output noise density from ngspice 47. The
96 circuits cross NMOS/PMOS, both channel orientations, zero/nonzero sheet
resistance coordinates, CAPMOD 0–2, QS/NQS and two temperatures. NQS uses
ELM=0 to avoid native drift stamp defects; positive diffusion areas,
ALPHA0=0, JS=0 and GMIN=0 isolate the independently qualified dynamic law.
The source is biased at nonzero common-mode voltage.

Check the committed tables with the independent ngspice-47 KLU executable.
The Rust fixture tool shares the case definitions with the numerical tests,
uses isolated scratch directories, and compares every finite binary64 value
(including signed zero). Checking is the default and does not change files.

```sh
cargo xtask native-bsim3v0-fixtures --ngspice /path/to/ngspice --check
```

The transient matrix contains 48 circuits and eight sample times each.
Both reference and solver use a 0.0625 ps maximum step. Independently
refining the initially discrepant body-current sample from 0.125 ps to
0.0625 ps and 0.03125 ps reduced the solver/native difference from 26 pA
to approximately 1 fA, with the original comparison tolerance unchanged.

Explicitly regenerate both tables (or select `--table circuit` /
`--table transient`) with:

```sh
cargo xtask native-bsim3v0-fixtures --ngspice /path/to/ngspice --capture
```

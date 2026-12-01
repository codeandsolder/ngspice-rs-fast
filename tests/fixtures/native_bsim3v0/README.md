# Native BSIM3 v3.0 independent circuit witnesses

The TSV contains operating-point drain voltage and supply current, complex
1 MHz gate-to-drain gain, and output noise density from ngspice 47. The
96 circuits cross NMOS/PMOS, both channel orientations, zero/nonzero sheet
resistance coordinates, CAPMOD 0–2, QS/NQS and two temperatures. NQS uses
ELM=0 to avoid native drift stamp defects; positive diffusion areas,
ALPHA0=0, JS=0 and GMIN=0 isolate the independently qualified dynamic law.
The source is biased at nonzero common-mode voltage.

Regenerate with the independent native executable and an existing scratch
directory:

```sh
uv run --no-project python -B tests/fixtures/native_bsim3v0/generate.py /path/to/ngspice /path/to/scratch > tests/fixtures/native_bsim3v0/circuit.tsv
```

The transient matrix contains 48 circuits and eight sample times each.
Both reference and solver use a 0.0625 ps maximum step. Independently
refining the initially discrepant body-current sample from 0.125 ps to
0.0625 ps and 0.03125 ps reduced the solver/native difference from 26 pA
to approximately 1 fA, with the original comparison tolerance unchanged.

```sh
uv run --no-project python -B tests/fixtures/native_bsim3v0/transient.py /path/to/ngspice /path/to/scratch > tests/fixtures/native_bsim3v0/transient.tsv
```

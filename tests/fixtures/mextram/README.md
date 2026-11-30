# MEXTRAM 504.12.1 independent circuit witnesses

Reference: official July 2016 504.12.1 Verilog-A distribution from
https://www.eng.auburn.edu/~niuguof/mextram/codes/index.html . The archive
SHA-256 is `17056001d10896dbc8c6f4816d501f8d10210186b3ae245837403253382d298c`.
Compile the isothermal `vacode/bjt504.va` and thermal `vacode/bjt504t.va` using
OpenVAF-reloaded 23.5.0 (OSDI 0.4) and execute in ngspice 47. As in the
producer reference preparation, use the standard disciplines include for the
reference's discipline header. Neither reference source nor binary is bundled.

From the repository root:

```sh
cargo xtask mextram-fixtures --isothermal /path/to/bjt504.osdi --thermal /path/to/bjt504t.osdi --check
```

Omit `--check` to intentionally regenerate the witness files. The check compares
parsed binary64 values, independent of decimal formatting.

The generator uses a fresh temporary directory and one ngspice thread. No
Rust kernel participates in reference generation. The four physical cases
exercise both polarities, all buried-layer exact-short combinations, reverse
and forward base/collector bias, temperature from -40 to 125 °C, and different
model MULT, instance AREA and instance M. Explicit EXMOD=0 and EXPHI=0
match the source-selected PSpice defaults. Other non-default parameters are
specified in the generator. The OSDI reference MULT is the product of those
three independent source factors.

`ports.tsv`: 112 measurements at four independent terminal excitations and
seven frequencies, with DC currents and real/imaginary small-signal
admittance; current signs are into the physical device. `transient.tsv`:
192 terminal-current samples on a collector/base ramp with fixed emitter
and substrate. `noise.tsv`: collector-current noise amplitude transferred
through an ideal noiseless current sensor. `thermal.tsv` contains the complete
five-port electrothermal AC matrix at four biases, and `feedback.tsv` uses a
floating thermal pin and loaded collector to measure self-heating and coupled
small-signal feedback. Thermal reference coordinates are converted from
model-local temperature rise to the solver’s circuit-relative rise. These independently executed
public-reference results are not a claim of proprietary PSpice equivalence.

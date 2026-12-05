# Lexical model and definition witnesses

Independent operating points and model/device identities measured with
ngspice 47. The fixtures preserve the original electrical decks, replacing
interactive control commands with a single operating-point analysis. Each
case records acceptance, the actual named values and, where applicable,
the expanded device/model identities or selected MOS model reported by
ngspice. The cases vary root/local spelling, declaration order, bin
geometry, lexical owners through five levels, branch references, numerical
parameter inheritance, inactive syntax, and duplicate definitions.

Linear witnesses use a roundoff-scale comparison; nonlinear values use
the physical-model conformance scale. Exact selected model names and
expanded identities are checked independently of numerical agreement.

The separate passive-retention fixture covers 30 native R/C/L decks with
model-only, leading/following scalar, and leading/following braced values,
with and without an independent model-retaining instance. Source-card
retention is tested before expression evaluation; accepted decks also
check the selected source model, prepared principal value, and OP voltage
and current against ngspice 47.

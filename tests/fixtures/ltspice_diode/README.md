# LTspice diode source binding witnesses

The numeric measurements are independent synthetic LTspice 24.0.12
witnesses, not outputs of either Rust implementation.

The fn-ac, fn-noise, fn-transient and junction-intrinsic/sidewall
fixtures are copied unchanged from the public model-kernel-diode
producer at revision a6ee1cc2dedd14d044410d060490e5d39e44820b.
Its fixture README files describe the raw vendor measurements and
sign conventions. The fn-geometry-ac table is the independently measured
source-spelling witness from solver issue #258, including inert fields,
model defaults, explicit instance overrides and invalid domains.

The AC table measures current at the external voltage source, not a
vendor internal diode current observation (which can use a different
scale). The solver tests run the same source decks through the accepted
LTspice source preprocessor and explicit analysis requests.

DC/AC source-analysis tests use the typed source-plan binder. Electrical
witnesses with vendor-only output selection, noise operands or integration
policy execute explicit native analysis requests on the unchanged prepared
circuit. The transient witness selects Gear and an accepted-point schedule
with the original 2 ms integration ceiling. This tests constitutive laws,
not execution of the vendor's output-control language. The original source
and numeric measurement files remain unchanged.

The `noise-side-extra` tables retain the independent current-biased LTspice
24.0.12 semiconductor witnesses from the earlier #258 checkpoint: dominant
bulk or sidewall resistance, multiplicity, series count, and flicker noise.
They include bias voltage, AC gain and total input/output noise; the VP case
exercises the accepted prepared dynamic recovery artifact.

The vp-transient table is copied unchanged from producer revision
27088b5b8c8b08eb5244bb3e95e11d7222f2f1dc. It covers eight independent
LTspice reference runs (OP/UIC, area 0.5/2, absent/present sidewall).
The native witness selects Gear and a 1 ps integration ceiling;
comparison uses bracketed accepted-point interpolation, including exact
endpoints. Only the vendor UIC bookkeeping sample at t=0 is excluded.

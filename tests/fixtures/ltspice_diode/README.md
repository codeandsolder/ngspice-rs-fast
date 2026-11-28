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
LTspice source preprocessor and typed analysis plan.

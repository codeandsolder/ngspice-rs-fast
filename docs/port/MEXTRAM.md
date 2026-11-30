# MEXTRAM 504.12.1 (#234)

The native solver binds the public MEXTRAM artifact for explicit
`pspice_mextram50412p1_npn` and `pspice_mextram50412p1_pnp` model families.
PSpice preprocessing selects these families for bipolar LEVEL=2; a native
`NPN` or `PNP` card retains the native bipolar model selection.

The producer owns the complete physical equations, analytic Jacobians,
limiting, internal-node layout, temperature and noise transfer. The
prepared-device adapter allocates and binds the terminal and hidden rows.
The optional fourth electrical terminal defaults to ground. Source
elaboration is transactional; rejected source parameters or artifact
construction leave no partially allocated circuit topology.

The model declaration is compiled using the ambient GMIN context only
when no explicit model GMIN is present. The artifact receives the
unmodified circuit ambient and applies its own model/instance temperature
policy; the solver does not apply the temperature offset twice. TREF is
the model's own nominal reference. AREA and M are independent source
factors of the combined physical multiplicity, so neither is silently
mapped to a direct numeric override of that combined slot. Changing the
source occurrence requires re-elaboration.

Independent circuit reference fixtures in `tests/fixtures/mextram` use the
official MEXTRAM 504.12.1 model compiled through OpenVAF and executed by
ngspice 47. The generators record DC terminal currents, complex AC
admittance, noise and refined transient traces. The port grid covers NPN
and PNP, forward/reverse/saturated regimes, buried-layer topology,
multiplicity, temperature and 1 MHz/1 GHz frequencies. The transient
reference is independently refined with two maximum timesteps; corners
of the piecewise-linear excitation are not used as pointwise derivative
witnesses. No proprietary simulator equivalence is asserted.

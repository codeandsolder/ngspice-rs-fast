# Finite physical transformer composition

The source-neutral API is
`devices::transformer::composite::PhysicalTransformer`. Prepare it with an
ordered signed turns vector and explicit `PhysicalTransformerParameters`;
bind it to an ordered array of differential `PortTerminals` under the
fully resolved instance name. Preparation validates coefficients and shares
immutable finite winding material; binding is transactional and allocates
occurrence-local nodes, devices and branch currents. The producer owns
dialect-specific expressions, defaults, parameter dependency tracking and
re-preparation: changes to resolved turns or parasitic coefficients require
a newly prepared recipe and binding in the re-elaborated circuit.

The existing regularized winding core is reused without a second winding
matrix. The physical elements are:

- Primary capacitance across the external primary differential terminals.
- An insulation conductance from the external primary positive terminal
  to each secondary positive terminal, not to the secondary negative
  terminal or the internal primary.
- Series R and leakage L between the external and internal primary positive
  terminals, with a conductance in parallel across the entire series branch.
  Zero R or L omits the corresponding element; if both are zero the branch
  is a wire and its parallel conductance has no voltage across it.
- Magnetizing storage and a conductance across the internal primary.

These are ordinary native passive stamps and storage elements, not a
netlist expansion into controlled sources. The external positive terminal
currents use explicit zero-voltage branch constraints with probe aliases
that are not additional shunt sites. The first is `i(instance)`; subsequent
ones are `i(instance:winding1)`, etc., in the given order. They include
the external capacitance and insulation currents. When insulation paths
carry common-mode current, the current entering a negative terminal need
not equal the negative of its positive-terminal current.

Magnetizing storage may be linear or monotonic and saturating. For current
i entering the internal primary positive terminal,

    Phi(i) = Lsat*i + (L0-Lsat)*I0*atan(i/I0)
    dPhi/di = Lsat + (L0-Lsat)/(1+(i/I0)^2)

with 0 < Lsat <= L0 and I0 > 0. The nonlinear storage branch uses the same
companion, convergence and physical residual assembly as polynomial
storage. Its equation is voltage minus the time derivative of signed
flux. The AC descriptor uses the differential, not the secant inductance.
Physical Taylor coefficients integrate the analytic differential via the
chain rule. Optional initial current belongs to each native magnetic
storage branch, including the series leakage branch.

Positive dissipative conductances generate ordinary thermal noise at
circuit temperature. A finite negative magnetizing conductance is an
active shunt, not a thermal resistor with positive noise inferred from
its magnitude: noise analysis rejects its undefined thermal PSD. Other
parasitic resistances and conductances are nonnegative. Nonfinite or
unrepresentable coefficients, invalid ports and duplicate generated
identities are rejected.

The independent native fixtures in
`tests/fixtures/physical_transformer` cover 2, 3, 5 and 8 windings,
mixed signed turns, differential and common-mode forcing with all
parasitics, biased saturation AC and voltage ramps/reversal. Further
tests check signed integrated flux, order-64 physical DAE Taylor
coefficients, atomic rejection, external hierarchical current references
and equilibrium thermal noise.

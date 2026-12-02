# Native ideal transformer

The memoryless transformer is separate from finite-inductance K-coupled
windings. It has no magnetic energy, loss, leakage or magnetizing current.
A finite magnetizing branch, when desired, is an explicit separate component.

```spice
Atra %gd[(p 0) (s 0) (t 0)] tr
.model tr ideal_transformer(turns=[2 4 -1])
```

A vector of differential terminal pairs is ordered with the corresponding
signed turns. Two or more finite nonzero turns are required, with finite
nonzero ratios to the first winding. Equal positive and negative terminals
on a winding are rejected. Different windings can share terminals. The
normalized ratio vector is immutable declaration-scoped preparation: model
occurrences share it, while terminal binding and winding-current row
allocation remain entirely instance-local.

Let r_i = N_i / N_0, v_i = V(p_i) - V(n_i), and i_i be current entering p_i.
Each winding gets one explicit branch current and its KCL incidence. The
first branch equation is sum(r_i i_i) = 0. Remaining branch equations
are v_i - r_i v_0 = 0. Thus total instantaneous electrical power is zero.
The same sparse operator is used for OP/DC, AC, transient and linear
descriptor assembly; no dynamic matrix entries are added.

The first winding is observed by i(atra) and is the ordinary named F/H
current-control branch. Remaining winding currents have identities
i(atra:winding1), i(atra:winding2), etc. The index is zero-based. The same
explicit references select physical branch currents in F/H controls,
behavioral expressions, save/print/measure requests, and transfer-function
outputs. Subcircuit flattening preserves local and explicit descendant
references (e.g. X1::Atra:winding1). Invalid indices and colliding instance
names are errors. These currents are not additional sensing sources.

Output impedance from a current probe excites the corresponding physical
winding with a unit series voltage. For the reference winding, the unit
perturbation is distributed across all voltage-ratio constraints with
weights -r_k; the ampere-turn equation stays homogeneous. A secondary
winding excites its own ratio equation.

The independent three-winding witness uses a zero-volt current sensor
followed by E voltage constraints and reciprocal F current injection in
stock ngspice-47. For a 3 V primary, ratios 1, 2, -0.5, and secondary loads
1k and 2k, its voltages are 3, 6, -1.5 V and branch currents are 12.375,
-6, 0.75 mA. The native implementation does not expand into those sources.


The four-winding AC regression in tests/fixtures/ideal_transformer compares
all differential voltages and complex winding currents against independently
loaded E/F sources at four frequencies spanning three decades. It also checks total real and reactive
power conservation and a floating secondary with a separate common-mode
bias. A genuinely unreferenced secondary remains singular.

The transient UIC regression discharges a 1 µF secondary capacitor through
a 1 kΩ primary resistor at a turns ratio of 2. The reflected primary
capacitance is 4 µF; the analytic time constant is 4 ms and pole is
-250 rad/s. Independent E/F-source references verify the initial-charge,
pole and thermal-noise results without relying on a native transformer.

Scalar sensitivity replay retains the fixed transformer equations in both
DC and AC. The turns vector is not exposed as a scalar sensitivity setter.

For finite magnetic storage and resolved parasitic networks, see [physical transformer composition](PHYSICAL_TRANSFORMER.md).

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
on a winding are rejected. Different windings can share terminals.

Let r_i = N_i / N_0, v_i = V(p_i) - V(n_i), and i_i be current entering p_i.
Each winding gets one explicit branch current and its KCL incidence. The
first branch equation is sum(r_i i_i) = 0. Remaining branch equations
are v_i - r_i v_0 = 0. Thus total instantaneous electrical power is zero.
The same sparse operator is used for OP/DC, AC, transient and linear
descriptor assembly; no dynamic matrix entries are added.

The first winding is observed by i(atra) and is the ordinary named F/H
current-control branch. Remaining currents have indexed output identities
i(atra:winding1), i(atra:winding2), etc. The index is zero-based.

The independent three-winding witness uses a zero-volt current sensor
followed by E voltage constraints and reciprocal F current injection in
stock ngspice-47. For a 3 V primary, ratios 1, 2, -0.5, and secondary loads
1k and 2k, its voltages are 3, 6, -1.5 V and branch currents are 12.375,
-6, 0.75 mA. The native implementation does not expand into those sources.

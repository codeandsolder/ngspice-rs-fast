# Native rail-gate electrical replay

Independent QSPICE terminal-current and noise witnesses from producer commit
9ba73f0599766131adb5d31856747043c3d7f719, dated November 29, 2026.
The tables retain every source measurement unchanged. Only the attributes
column has been converted to explicit, source-neutral native parameters:
source/sink resistance defaults and aliases, nonnegative capacitance and
undervoltage values, rounded initial logic, and the measured off and damping
scales. Documented no-op multiplicity and instance temperature do not enter
the native recipe. Source defaults are not inferred by the native solver.
The source XOR selector maps to exactly-one rather than parity.

Noise replay corrects for the documented reference versus native Boltzmann
constant (1.380649e-23 versus 1.38064852e-23). Zero transfer has no physical
finite input-referred PSD; those rows still qualify output-referred PSD.

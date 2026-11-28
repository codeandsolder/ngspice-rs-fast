# EKV 2.6 independent circuit witnesses

The intrinsic reference is public EKV revision 15:
https://github.com/ekv26/model/tree/137e7779c66d282113ce5802843f546869cb8c05
(compiled with OpenVAF-reloaded 23.5.0, OSDI 0.4, and run in ngspice 47).
No Rust kernel is involved in reference generation.

Run generate.sh in a scratch directory containing the reference ekv.osdi.
The 56 port rows comprise four independent AC excitations per bias point;
the DC currents and external conductance/capacitance columns are measured
at the four ideal terminal voltage sources. The full-device cases use
explicit external resistors and overlap capacitances, plus independent
behavioral exponential junction currents and integrated depletion and
diffusion charges. The charge voltage drives a 1 pF capacitor and its
current is mirrored back into the junction. This avoids substituting the
native ngspice diode's cubic reverse continuation for EKV's exponential law.
At 27 C the reference thermal voltage is 0.02586492315346030 V.

The other three reference decks generate the transient, thermal-noise and
flicker-noise TSVs. Source model cards explicitly select the public
reference's physical parameter values; this is not a proprietary PSpice
binary equivalence claim.

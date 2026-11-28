# EKV 2.6 source-selected compact device (#233)

The solver consumes the producer's `model-kernel-ekv` physical artifact,
not a second copy of the EKV equations. PSpice LEVEL=5 MOS declarations
normalize to explicit `pspice_ekv26_nmos` or `pspice_ekv26_pmos` families.
Native NMOS/PMOS LEVEL=5 remains the BSIM2 selector.

The lexical model resolver supplies ordered, evaluated model setters.
The producer resolves the instance's drawn geometry, parallel/series
segmentation, junction geometry, contact/sheet resistances, overlap,
temperature and noise parameters. The factory applies the ordinary
geometry scaling convention before binding explicit instance setters.
The descriptor allocates only the internal series nodes actually needed.
The generic prepared-device adapter then handles:

- four-terminal current residuals and analytic Jacobians;
- conservative charges, transient companion history, AC charge Jacobians;
- junction limiting and exact static convergence confirmation;
- coherent noise generators, including internal resistances.

Geometry slots are structural in the full-device artifact because
changing them may change diffusion geometry and resistance topology.
Source-plan parameter changes re-elaborate the occurrence; direct numeric
instance sweeps cannot bypass that boundary. The artifact owns the full
resolved occurrence, so geometrically different instances do not yet
share one homogeneous tile. Ambient temperature changes reprepare the
kernel. The producer owns the absolute/relative temperature policy and
the solver records it for observations without applying it a second time.
Changing the circuit nominal temperature when it supplied the model
default requires re-elaboration.

The public revision-15 Verilog-A/OSDI reference supplies independent
intrinsic current, AC, transient and noise witnesses. Full-device external
port tests use an independently constructed network around that reference
with floating internal nodes. The junction equations in that network use
exponential reverse current rather than the native ngspice diode's cubic
reverse continuation. Reference generation is documented in
`tests/fixtures/ekv/README.md`. This is a physical EKV 2.6 qualification,
not proprietary simulator bit-for-bit equivalence.

The producer explicitly rejects unsupported NQS and statistical mismatch
setters. Higher-order physical Taylor coefficients are not declared by
the EKV artifact, so analyses requiring those coefficients cannot infer
them from DC/AC data. General circuit MOS geometry-default options remain
outside the currently implemented option contract.

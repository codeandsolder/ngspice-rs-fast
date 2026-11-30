# Source-selected MEXTRAM 504.12.1

PSpice BJT `LEVEL=2` selects the producer's explicit
`pspice_mextram50412p1_npn` or `pspice_mextram50412p1_pnp` family. Native
BJT `LEVEL=2` remains Gummel–Poon. The explicit family never falls back to
Gummel–Poon. All parameter defaults, alias resolution, physical equations,
resistance collapse, analytic derivatives and trial policy reside in
`model-kernel-mextram` and its producer-side source binder. The consumer
retains the ordinary ordered model/instance setters and binds the resulting
artifact through the shared `PreparedDevice` path.

PSpice occurrences provide C/B/E/S in that order; omitted S is grounded.
Hidden epilayer, base, emitter and buried-layer coordinates are allocated
transactionally in descriptor order. Model MULT × instance AREA × instance M
scales the complete physical device. Temperature policy is bound once by the
producer, with the circuit candidate ambient passed in kelvin; DTA remains
part of the physical law. Model GMIN, when explicit, overrides circuit GMIN.
Ordinary circuit GMIN and the effective multiplicity are independent physical
slots. Immutable artifacts are shared per model declaration and temperature
policy; lane preparation and history remain per occurrence.

The same physical F/Q/G/C point drives ordinary Newton, companion transient,
physical DAE, small signal and PZ. Noise uses the producer's generalized
complex injection vectors, including correlated RF contributions. The shared
trial limiter is used rather than a Gummel–Poon junction substitute. Exact
Taylor is not declared by this producer. PSpice binding is isothermal;
explicit external/internal thermal artifacts can use the general prepared
interface, but no fifth source terminal is silently interpreted as thermal.
Unsupported source instance flags and parameters are rejected. The effective
multiplicity slot is not exposed as an independent AREA or M source setter.

Independent witness provenance and regeneration: `tests/fixtures/mextram/README.md`.

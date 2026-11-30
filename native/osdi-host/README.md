# Explicit native OSDI callback host

The Rust solver does not dynamically load native code itself. An application
selects a trusted OSDI artifact by SHA-256, admits the exact bytes with
`AdmittedModule::admit`, and explicitly supplies the absolute helper path to
`NativeRuntime::start`. Each runtime owns an independent native session. The finalized circuit uses the same helper path to create independent run sessions, with setup repeated only when the physical setup context changes.
This is a process boundary, not a sandbox: execute only trusted models and
host programs. No compiler, library search, or implicit deck inference is
performed by the Rust runtime.

Build the optional helper on Linux with a native C17 toolchain:

```sh
cc -std=c17 -O2 -Wall -Wextra -Werror -Wconversion -Wshadow \
    native/osdi-host/host.c -ldl -lm -o /chosen/build/directory/osdi-host
```

The helper loads a sealed memory-file snapshot and checks the loaded ABI
version, descriptor count and stride. It binds parameter ordinals, model and
instance allocations, compact node indices, Jacobian pointers and state slots
once, before evaluation. Batched requests contain only numerical solution,
state and analysis inputs; results contain sparse derivatives, native affine
RHS contributions, charge residuals, state, limiting and timestep outputs.
The binary protocol is private to the matching solver and helper version,
uses the host's byte order and is intentionally not a compatibility API.

The independent stateful fixture can be built with either ABI minor version:

```sh
cc -std=c17 -O2 -Wall -Wextra -Werror -fPIC -shared \
    -I native/osdi-host -DMINOR=3 tests/fixtures/osdi/stateful.c \
    -o /chosen/build/directory/runtime-fixtures/stateful-03.osdi
```

Repeat with `-DMINOR=4` and `stateful-04.osdi` to test 0.4. Set
`OSDI_REFERENCE_DIR` to the chosen build directory for the explicit ignored
integration tests. Real-model conformance additionally requires the prepared
reference artifacts. The helper is optional: ordinary Rust builds remain
independent of a native C compiler or a dynamic loader.

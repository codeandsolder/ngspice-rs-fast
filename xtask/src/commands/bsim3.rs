//! Extract BSIM3 interface facts, not C implementation code. The committed
//! tables are offline input-schema artifacts; Cargo never needs the C tree.
use super::ifparm::{self, Spec};

const USAGE: &str = "usage: cargo xtask bsim3-schema --source <ngspice-checkout> [--check]";

const SPEC: Spec = Spec {
    directory: "bsim3",
    prefix: "BSIM3_",
    command: "bsim3-schema",
    interface_inputs: "{b3.c,bsim3def.h,b3mpar.c,b3par.c}",
    model_table: "BSIM3mPTable",
    instance_table: "BSIM3pTable",
    setup_file: "b3set.c",
    instance_boundary: "for (here = BSIM3instances",
    model_expected: 429,
    instance_expected: 49,
    literal_expected: 376,
};

pub(super) fn main(root: &std::path::Path, args: &[String]) -> Result<(), String> {
    let parsed = ifparm::args(args, USAGE)?;
    let source = parsed.source;
    let files = [
        "b3.c",
        "bsim3def.h",
        "b3mpar.c",
        "b3par.c",
        "b3set.c",
        "b3temp.c",
    ]
    .map(|name| format!("src/spicelib/devices/bsim3/{name}"));
    let revision = ifparm::revision(&source, &files)?;
    let read = |name: &str| ifparm::read(&source, &SPEC, name);
    let text = ifparm::parameters(
        &SPEC,
        &read("b3.c")?,
        &read("bsim3def.h")?,
        &read("b3mpar.c")?,
        &read("b3par.c")?,
        &revision,
    )?;
    ifparm::emit(root, "src/devices/bsim3/parameters.rs", &text, parsed.check)?;
    if parsed.check {
        println!("BSIM3 source schema facts match {revision} (429 model, 49 instance entries)");
    }
    Ok(())
}

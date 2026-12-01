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

const V32: Spec = Spec {
    directory: "bsim3v32",
    prefix: "BSIM3v32_",
    command: "bsim3-schema",
    interface_inputs: "{b3v32.c,bsim3v32def.h,b3v32mpar.c,b3v32par.c}",
    model_table: "BSIM3v32mPTable",
    instance_table: "BSIM3v32pTable",
    setup_file: "b3v32set.c",
    instance_boundary: "for (here = BSIM3v32instances",
    model_expected: 428,
    instance_expected: 45,
    literal_expected: 0,
};

const V0: Spec = Spec {
    directory: "bsim3v0",
    prefix: "BSIM3v0_",
    command: "bsim3-schema",
    interface_inputs: "{b3v0.c,bsim3v0def.h,b3v0mpar.c,b3v0par.c}",
    model_table: "BSIM3v0mPTable",
    instance_table: "BSIM3v0pTable",
    setup_file: "b3v0set.c",
    instance_boundary: "for (here = BSIM3v0instances",
    model_expected: 354,
    instance_expected: 25,
    literal_expected: 0,
};

pub(super) fn main(root: &std::path::Path, args: &[String]) -> Result<(), String> {
    let parsed = ifparm::args(args, USAGE)?;
    generate(
        root,
        &parsed,
        &SPEC,
        ["b3.c", "bsim3def.h", "b3mpar.c", "b3par.c"],
        "src/devices/bsim3/parameters.rs",
    )?;
    generate(
        root,
        &parsed,
        &V32,
        ["b3v32.c", "bsim3v32def.h", "b3v32mpar.c", "b3v32par.c"],
        "src/devices/bsim3/parameters_v32.rs",
    )?;
    generate(
        root,
        &parsed,
        &V0,
        ["b3v0.c", "bsim3v0def.h", "b3v0mpar.c", "b3v0par.c"],
        "src/devices/bsim3/parameters_v0.rs",
    )
}

fn generate(
    root: &std::path::Path,
    parsed: &ifparm::Args,
    spec: &Spec,
    names: [&str; 4],
    output: &str,
) -> Result<(), String> {
    let source = &parsed.source;
    let files = names.map(|name| format!("src/spicelib/devices/{}/{name}", spec.directory));
    let revision = ifparm::revision(source, &files)?;
    let [table, header, model_setters, instance_setters] =
        names.map(|name| ifparm::read(source, spec, name));
    let text = ifparm::parameters(
        spec,
        &table?,
        &header?,
        &model_setters?,
        &instance_setters?,
        &revision,
    )?;
    ifparm::emit(root, output, &text, parsed.check)?;
    if parsed.check {
        println!(
            "{} source schema facts match {revision} ({} model, {} instance entries)",
            spec.directory, spec.model_expected, spec.instance_expected
        );
    }
    Ok(())
}

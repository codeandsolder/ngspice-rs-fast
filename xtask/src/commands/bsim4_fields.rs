//! Extract BSIM4 scalar field declarations.
//!
//! Extract the numeric field declarations of BSIM4's three C structs
//! (`sBSIM4model`, `bsim4SizeDependParam`, `sBSIM4instance`) as Rust struct
//! definitions: field names and scalar types only. The BSIM4 port keeps C's
//! field names (without the `BSIM4` prefix) so that `b4set.c`, `b4temp.c` and
//! `b4ld.c` can be followed statement by statement. No formula, default or
//! comment text is copied; pointers, arrays and matrix bindings are skipped.
use std::collections::BTreeSet;
use std::fmt::Write as _;
use syn::{
    BinOp, Expr, Member,
    visit::{self, Visit},
};

/// One scalar field of a C struct.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Field {
    /// The C member name, e.g. `BSIM4vth0`.
    c_name: String,
    /// `f64`, `i32`, `bool` (a `:1` given bit) or `String` (`char *`).
    kind: &'static str,
}

/// Members of the struct whose body starts at `opening`, in declaration order.
fn members(header: &str, opening: &str, closing: &str) -> Result<Vec<Field>, String> {
    let start = header
        .find(opening)
        .ok_or_else(|| format!("bsim4def.h: missing `{opening}`"))?;
    let body = &header[start + opening.len()..];
    let end = body
        .find(closing)
        .ok_or_else(|| format!("bsim4def.h: unterminated `{opening}`"))?;
    let mut fields = Vec::new();
    for line in body[..end].lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with("struct ") {
            continue;
        }
        let words: Vec<&str> = line.trim_end_matches(';').split_whitespace().collect();
        let field = match words.as_slice() {
            ["double", name] if !name.contains(['*', '[']) => Field {
                c_name: (*name).into(),
                kind: "f64",
            },
            ["int", name] | ["const", "int", name] if !name.contains(['*', '[']) => Field {
                c_name: (*name).into(),
                kind: "i32",
            },
            ["unsigned", name, ":1"] | ["unsigned", name, ":", "1"] => Field {
                c_name: (*name).into(),
                kind: "bool",
            },
            ["char", name] if name.starts_with('*') && !name[1..].contains(['*', '[']) => Field {
                c_name: name[1..].into(),
                kind: "String",
            },
            // Pointers, matrix bindings, noise arrays and OpenMP/KLU blocks.
            ["double" | "BindElement" | "char", ..] => continue,
            _ => return Err(format!("bsim4def.h: unrecognised member `{line}`")),
        };
        if !field
            .c_name
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'_')
        {
            return Err(format!("bsim4def.h: unexpected member name `{line}`"));
        }
        fields.push(field);
    }
    Ok(fields)
}

/// The Rust spelling of a C member: the `BSIM4` prefix removed, a raw
/// identifier for Rust keywords.
fn rust_name(c_name: &str) -> String {
    let name = c_name.strip_prefix("BSIM4").unwrap_or(c_name);
    if matches!(
        name,
        "type" | "pub" | "mod" | "ref" | "in" | "fn" | "use" | "as"
    ) {
        format!("r#{name}")
    } else {
        name.into()
    }
}

/// Brace depth of setup source lines, ignoring braces in quoted C strings
/// and character literals. The source has already had block comments removed.
fn setup_depths(lines: &[&str]) -> Result<Vec<usize>, String> {
    let mut depth = 0_usize;
    let mut depths = Vec::with_capacity(lines.len());
    let mut quote = None;
    let mut escaped = false;
    for line in lines {
        depths.push(depth);
        for byte in line.bytes() {
            if let Some(end) = quote {
                if escaped {
                    escaped = false;
                } else if byte == b'\\' {
                    escaped = true;
                } else if byte == end {
                    quote = None;
                }
            } else {
                match byte {
                    b'"' | b'\'' => quote = Some(byte),
                    b'{' => depth += 1,
                    b'}' => {
                        depth = depth
                            .checked_sub(1)
                            .ok_or("unbalanced BSIM4 setup braces")?;
                    }
                    _ => {}
                }
            }
        }
    }
    Ok(depths)
}

/// Whole-identifier member references in one cleaned C source line.
fn model_members(line: &str) -> impl Iterator<Item = &str> {
    line.split("model->").skip(1).map(|tail| {
        let end = tail
            .find(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .unwrap_or(tail.len());
        &tail[..end]
    })
}

/// Extract only independent model defaults. A literal within a selector
/// fallback or another conditional branch is not an unconditional fact.
/// The complete reviewed member count is checked before emitting typed code.
pub(super) fn independent_defaults(
    header: &str,
    setup: &str,
    facts: &[super::ifparm::LiteralDefault],
) -> Result<String, String> {
    let clean = super::ifparm::strip_comments(setup)?;
    let end = clean
        .find("for (here = BSIM4instances")
        .ok_or("missing BSIM4 instance boundary")?;
    let lines: Vec<_> = clean[..end]
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .collect();
    let depths = setup_depths(&lines)?;
    let header = super::ifparm::strip_comments(header)?;
    let model = members(&header, "typedef struct sBSIM4model\n{", "} BSIM4model")?;
    let mut out = String::from(
        "\nuse super::fields::Model;\n\n/// Independent given-guarded defaults, extracted from the model-loop body.\n#[rustfmt::skip]\n#[expect(clippy::too_many_lines, reason = \"generated typed field assignments; no handwritten physics\")]\npub(super) const fn apply_independent_defaults(m: &mut Model) {\n",
    );
    let mut seen = BTreeSet::new();
    let mut prior_members = BTreeSet::new();
    for (index, triple) in lines.windows(3).enumerate() {
        if index > 0 {
            prior_members.extend(model_members(lines[index - 1]));
        }
        // The first statement is a direct child of the outer model loop.
        // Require a completed predecessor, excluding unbraced nested ifs.
        if depths[index] != 2
            || index == 0
            || !lines[index - 1].ends_with([';', '{', '}'])
            || triple[2].starts_with("else")
        {
            continue;
        }
        let Some(given) = triple[0]
            .strip_prefix("if (!model->")
            .and_then(|s| s.strip_suffix(')'))
        else {
            continue;
        };
        let Some((field, literal)) = triple[1]
            .strip_prefix("model->")
            .and_then(|s| s.split_once('='))
        else {
            continue;
        };
        let field = field.trim();
        let Some(value) = literal
            .trim()
            .strip_suffix(';')
            .and_then(|s| s.trim().parse::<f64>().ok())
        else {
            continue;
        };
        // Hoisting is safe only if the destination and controlling given
        // bit have not been referenced earlier. New dependencies require review.
        if prior_members.contains(field) || prior_members.contains(given) {
            return Err(format!("BSIM4 default no longer independent: {field}"));
        }
        let fact = facts
            .iter()
            .find(|fact| fact.field == field && fact.given == given)
            .ok_or_else(|| {
                format!("BSIM4 independent default without verified schema fact: {field}")
            })?;
        if value.to_bits() != fact.value.to_bits() || !seen.insert(field) {
            return Err(format!("inconsistent BSIM4 independent default: {field}"));
        }
        let member = model
            .iter()
            .find(|member| member.c_name == field)
            .ok_or_else(|| format!("missing BSIM4 member {field}"))?;
        let literal = match member.kind {
            "f64" => fact.formatted(),
            "i32" => literal
                .trim()
                .strip_suffix(';')
                .ok_or("missing semicolon")?
                .trim()
                .parse::<i32>()
                .map_err(|e| e.to_string())?
                .to_string(),
            kind => return Err(format!("unexpected BSIM4 literal destination type {kind}")),
        };
        writeln!(
            out,
            "    if !m.{} {{ m.{} = {literal}; }}",
            rust_name(given),
            rust_name(field)
        )
        .map_err(|e| e.to_string())?;
    }
    if seen.len() != 733 {
        return Err(format!(
            "BSIM4 independent default count changed: {} (expected 733); review dependency ordering",
            seen.len()
        ));
    }
    out.push_str("}\n");
    Ok(out)
}

fn emit_struct(
    out: &mut String,
    name: &str,
    c_struct: &str,
    fields: &[Field],
) -> Result<(), String> {
    let mut seen = std::collections::BTreeSet::new();
    for field in fields {
        if !seen.insert(rust_name(&field.c_name)) {
            return Err(format!("{c_struct}: duplicate member {}", field.c_name));
        }
    }
    writeln!(
        out,
        "\n/// `{c_struct}`'s scalar members ({} of them), in declaration order.\n\
         #[derive(Clone, Default)]\npub(in crate::devices) struct {name} {{",
        fields.len()
    )
    .map_err(|e| e.to_string())?;
    for field in fields {
        // Preserve the scalar schema even where the pinned C implementation
        // does not use a size-dependent member. Expectation expiry forces
        // review if a native device path starts reading one of these fields.
        if name == "SizeParam"
            && matches!(
                field.c_name.as_str(),
                "BSIM4cof1" | "BSIM4cof2" | "BSIM4cof3" | "BSIM4cof4" | "BSIM4k2ox"
            )
        {
            out.push_str(
                "    #[expect(\n        dead_code,\n        reason = \"retained C size-parameter schema member with no native read\"\n    )]\n",
            );
        }
        writeln!(
            out,
            "    pub(in crate::devices) {}: {},",
            rust_name(&field.c_name),
            field.kind
        )
        .map_err(|e| e.to_string())?;
    }
    out.push_str("}\n");
    // Emit only the named mutation interfaces used by native device paths.
    // Size-dependent parameters are accessed directly through typed members.
    let accessors: &[(&str, &str)] = match name {
        "Model" | "Instance" => &[("f64", "real"), ("i32", "int"), ("bool", "flag")],
        "SizeParam" => return Ok(()),
        _ => return Err(format!("unreviewed BSIM4 schema role {name}")),
    };
    writeln!(out, "\n#[rustfmt::skip]\nimpl {name} {{").map_err(|e| e.to_string())?;
    for &(kind, accessor) in accessors {
        if !fields.iter().any(|f| f.kind == kind) {
            return Err(format!("{c_struct}: missing {kind} accessor members"));
        }
        writeln!(
            out,
            "    /// The `{kind}` member named `c_name` in C, if there is one.\n    \
             pub(in crate::devices) fn {accessor}_mut(&mut self, c_name: &str) -> Option<&mut {kind}> {{\n        \
             Some(match c_name {{"
        )
        .map_err(|e| e.to_string())?;
        for field in fields.iter().filter(|f| f.kind == kind) {
            writeln!(
                out,
                "            \"{}\" => &mut self.{},",
                field.c_name,
                rust_name(&field.c_name)
            )
            .map_err(|e| e.to_string())?;
        }
        out.push_str("            _ => return None,\n        })\n    }\n");
    }
    out.push_str("    /// The value of a real C member by name.\n    pub(in crate::devices) fn real(&self, c_name: &str) -> Option<f64> {\n        Some(match c_name {\n");
    for field in fields.iter().filter(|f| f.kind == "f64") {
        writeln!(
            out,
            "            \"{}\" => self.{},",
            field.c_name,
            rust_name(&field.c_name)
        )
        .map_err(|e| e.to_string())?;
    }
    out.push_str("            _ => return None,\n        })\n    }\n");
    if name == "Instance" {
        emit_instance_test_members(out, fields)?;
    }
    out.push_str("}\n");
    Ok(())
}

fn emit_instance_test_members(out: &mut String, fields: &[Field]) -> Result<(), String> {
    // Positional access over the scalar (non-string) members, for records
    // that hold the whole struct as numbers (`.sens`).
    let scalars: Vec<&Field> = fields.iter().filter(|f| f.kind != "String").collect();
    out.push_str("    /// C member names of the scalar members, in declaration order.\n    #[cfg(test)]\n    pub(in crate::devices) const MEMBERS: &[&str] = &[\n");
    for field in &scalars {
        writeln!(out, "        \"{}\",", field.c_name).map_err(|e| e.to_string())?;
    }
    out.push_str("    ];\n\n");
    out.push_str("    /// The scalar members as numbers, in [`Self::MEMBERS`] order (`i32` exactly,\n    /// a given bit as 0 or 1).\n    #[cfg(test)]\n    pub(in crate::devices) fn to_values(&self) -> Vec<f64> {\n        vec![\n");
    for field in &scalars {
        let name = rust_name(&field.c_name);
        let expression = match field.kind {
            "f64" => format!("self.{name}"),
            "i32" => format!("f64::from(self.{name})"),
            _ => format!("f64::from(u8::from(self.{name}))"),
        };
        writeln!(out, "            {expression},").map_err(|e| e.to_string())?;
    }
    out.push_str("        ]\n    }\n\n");
    out.push_str("    /// Nonzero typed members for exhaustive ownership tests.\n    #[cfg(test)]\n    pub(in crate::devices) const fn seed_test_members(&mut self) {\n");
    for field in &scalars {
        let name = rust_name(&field.c_name);
        let value = match field.kind {
            "f64" => "1.",
            "i32" => "1",
            _ => "true",
        };
        writeln!(out, "        self.{name} = {value};").map_err(|e| e.to_string())?;
    }
    out.push_str("    }\n");
    Ok(())
}

/// `(C parameter ID, member)` for every `case` of an ask routine that reads
/// one real member (`value->rValue = <prefix>X;`), in source order.
fn real_asks(source: &str, prefix: &str) -> Result<Vec<(String, String)>, String> {
    let source = super::ifparm::strip_comments(source)?;
    let mut asks: Vec<(String, String)> = Vec::new();
    let mut pending: Vec<&str> = Vec::new();
    // The asks recorded for the last case group, dropped again when C goes
    // on to scale the value (`value->rValue *= ...`).
    let mut last = 0..0;
    for line in source.lines() {
        let line = line.trim().trim_start_matches('{').trim();
        if line.starts_with("value->rValue *=") {
            asks.drain(last.clone());
            last = 0..0;
            continue;
        }
        if let Some(rest) = line.strip_prefix("case ") {
            let id = rest.trim_end_matches(':').trim();
            if !id.starts_with("BSIM4_") {
                return Err(format!("ask: unexpected case `{line}`"));
            }
            pending.push(id);
        } else if let Some(rest) = line.strip_prefix("value->rValue = ") {
            if let Some(member) = rest
                .strip_suffix(';')
                .map(str::trim)
                .and_then(|r| r.strip_prefix(prefix))
                .filter(|m| m.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_'))
            {
                let start = asks.len();
                for &id in &pending {
                    asks.push((id.into(), member.into()));
                }
                last = start..asks.len();
            }
            pending.clear();
        } else if line.starts_with("value->") || line.starts_with("return") {
            pending.clear();
        }
    }
    Ok(asks)
}

/// The generated `asks.rs` text: the real asks of `b4mask.c` and `b4ask.c`
/// that read a member directly (`sens_getp()` succeeds only for these).
pub(super) fn asks(mask: &str, ask: &str, revision: &str) -> Result<String, String> {
    let model = real_asks(mask, "model->")?;
    let instance = real_asks(ask, "here->")?;
    if model.len() != 869 || instance.len() != 40 {
        return Err(format!(
            "b4mask.c/b4ask.c: {} model and {} instance plain real asks; review them",
            model.len(),
            instance.len()
        ));
    }
    let mut out = format!(
        "// Generated ask facts (C parameter IDs and the member each real ask\n\
         // reads), not C implementation code. Source: ngspice {revision},\n\
         // bsim4/{{b4mask.c,b4ask.c}}.\n\
         // Regenerate: cargo xtask bsim4-schema --source /path/to/ngspice\n\n\
         /// `b4mask.c`: `(model parameter ID, member)` asks that read one real member.\n\
         #[rustfmt::skip]\npub(super) const MODEL: &[(&str, &str)] = &[\n"
    );
    for (id, member) in &model {
        writeln!(out, "    (\"{id}\", \"{member}\"),").map_err(|e| e.to_string())?;
    }
    out.push_str("];\n\n/// `b4ask.c`: `(instance parameter ID, member)` asks that read one real member.\n#[rustfmt::skip]\npub(super) const INSTANCE: &[(&str, &str)] = &[\n");
    for (id, member) in &instance {
        writeln!(out, "    (\"{id}\", \"{member}\"),").map_err(|e| e.to_string())?;
    }
    out.push_str("];\n");
    Ok(out)
}

/// Direct scalar writes in the native translation.
///
/// Discover mutable instance arguments by their declared type. The production
/// routines write fields directly, including destructuring assignments; they
/// do not hide member writes behind untyped mutable aliases or macros.
#[derive(Default)]
struct InstanceWrites {
    owners: BTreeSet<String>,
    fields: BTreeSet<String>,
}

fn instance_argument(argument: &syn::FnArg) -> Option<String> {
    let syn::FnArg::Typed(argument) = argument else {
        return None;
    };
    let syn::Pat::Ident(binding) = argument.pat.as_ref() else {
        return None;
    };
    let ty = match argument.ty.as_ref() {
        syn::Type::Reference(reference) if reference.mutability.is_some() => {
            reference.elem.as_ref()
        }
        ty if binding.mutability.is_some() => ty,
        _ => return None,
    };
    let syn::Type::Path(path) = ty else {
        return None;
    };
    (path.qself.is_none()
        && path
            .path
            .segments
            .last()
            .is_some_and(|segment| segment.ident == "Instance"))
    .then(|| binding.ident.to_string())
}

impl InstanceWrites {
    fn is_instance(&self, expression: &Expr) -> bool {
        match expression {
            Expr::Path(base) => self.owners.iter().any(|owner| base.path.is_ident(owner)),
            Expr::Paren(paren) => self.is_instance(&paren.expr),
            Expr::Group(group) => self.is_instance(&group.expr),
            Expr::Unary(unary) if matches!(unary.op, syn::UnOp::Deref(_)) => {
                self.is_instance(&unary.expr)
            }
            _ => false,
        }
    }

    fn record(&mut self, expression: &Expr) {
        match expression {
            Expr::Field(field) => {
                if let Member::Named(member) = &field.member
                    && self.is_instance(&field.base)
                {
                    self.fields.insert(member.to_string());
                }
            }
            Expr::Paren(paren) => self.record(&paren.expr),
            Expr::Group(group) => self.record(&group.expr),
            Expr::Tuple(tuple) => {
                for element in &tuple.elems {
                    self.record(element);
                }
            }
            Expr::Array(array) => {
                for element in &array.elems {
                    self.record(element);
                }
            }
            Expr::Struct(structure) => {
                for field in &structure.fields {
                    self.record(&field.expr);
                }
            }
            _ => {}
        }
    }

    fn visit_routine(&mut self, signature: &syn::Signature, block: &syn::Block) {
        // A nested function cannot capture the enclosing function's locals.
        let owners = signature
            .inputs
            .iter()
            .filter_map(instance_argument)
            .collect();
        let previous = std::mem::replace(&mut self.owners, owners);
        self.visit_block(block);
        self.owners = previous;
    }
}

impl<'ast> Visit<'ast> for InstanceWrites {
    fn visit_item_fn(&mut self, function: &'ast syn::ItemFn) {
        if !test_only(&function.attrs) {
            self.visit_routine(&function.sig, &function.block);
        }
    }

    fn visit_impl_item_fn(&mut self, method: &'ast syn::ImplItemFn) {
        if !test_only(&method.attrs) {
            self.visit_routine(&method.sig, &method.block);
        }
    }

    fn visit_trait_item_fn(&mut self, method: &'ast syn::TraitItemFn) {
        if !test_only(&method.attrs)
            && let Some(block) = &method.default
        {
            self.visit_routine(&method.sig, block);
        }
    }

    fn visit_item_impl(&mut self, implementation: &'ast syn::ItemImpl) {
        if !test_only(&implementation.attrs) {
            visit::visit_item_impl(self, implementation);
        }
    }

    fn visit_item_trait(&mut self, declaration: &'ast syn::ItemTrait) {
        if !test_only(&declaration.attrs) {
            visit::visit_item_trait(self, declaration);
        }
    }

    fn visit_expr_assign(&mut self, expression: &'ast syn::ExprAssign) {
        self.record(&expression.left);
        visit::visit_expr_assign(self, expression);
    }

    fn visit_expr_binary(&mut self, expression: &'ast syn::ExprBinary) {
        if matches!(
            expression.op,
            BinOp::AddAssign(_)
                | BinOp::SubAssign(_)
                | BinOp::MulAssign(_)
                | BinOp::DivAssign(_)
                | BinOp::RemAssign(_)
                | BinOp::BitXorAssign(_)
                | BinOp::BitAndAssign(_)
                | BinOp::BitOrAssign(_)
                | BinOp::ShlAssign(_)
                | BinOp::ShrAssign(_)
        ) {
            self.record(&expression.left);
        }
        visit::visit_expr_binary(self, expression);
    }

    fn visit_expr_reference(&mut self, expression: &'ast syn::ExprReference) {
        if expression.mutability.is_some() {
            self.record(&expression.expr);
        }
        visit::visit_expr_reference(self, expression);
    }
}

fn test_only(attrs: &[syn::Attribute]) -> bool {
    attrs.iter().any(|attr| {
        attr.path().is_ident("test")
            || (attr.path().is_ident("cfg")
                && attr
                    .parse_args::<syn::Ident>()
                    .is_ok_and(|ident| ident == "test"))
    })
}

/// Resolve the same module tree Rust compiles, excluding test-only branches.
/// Reading at generator runtime also avoids embedding the build checkout path.
fn source_writes(path: &std::path::Path, visitor: &mut InstanceWrites) -> Result<(), String> {
    let source =
        std::fs::read_to_string(path).map_err(|err| format!("{}: {err}", path.display()))?;
    let syntax = syn::parse_file(&source).map_err(|err| format!("{}: {err}", path.display()))?;
    let parent = path
        .parent()
        .ok_or("module source lacks parent directory")?;
    let stem = path.file_stem().ok_or("module source lacks file stem")?;
    let module_dir = if stem == "mod" {
        parent.to_path_buf()
    } else {
        parent.join(stem)
    };
    item_writes(&syntax.items, parent, &module_dir, visitor)
}

fn item_writes(
    items: &[syn::Item],
    source_dir: &std::path::Path,
    module_dir: &std::path::Path,
    visitor: &mut InstanceWrites,
) -> Result<(), String> {
    for item in items {
        match item {
            syn::Item::Fn(function) => visitor.visit_item_fn(function),
            syn::Item::Impl(implementation) => visitor.visit_item_impl(implementation),
            syn::Item::Trait(declaration) => visitor.visit_item_trait(declaration),
            syn::Item::Mod(module) if !test_only(&module.attrs) => {
                let name = module.ident.to_string();
                if let Some((_, children)) = &module.content {
                    let child_dir = module_dir.join(&name);
                    item_writes(children, &child_dir, &child_dir, visitor)?;
                    continue;
                }
                let explicit = module
                    .attrs
                    .iter()
                    .find(|attr| attr.path().is_ident("path"));
                let path = if let Some(attr) = explicit {
                    let syn::Meta::NameValue(value) = &attr.meta else {
                        return Err(format!("invalid path attribute on {name}"));
                    };
                    let Expr::Lit(syn::ExprLit {
                        lit: syn::Lit::Str(path),
                        ..
                    }) = &value.value
                    else {
                        return Err(format!("nonliteral path attribute on {name}"));
                    };
                    source_dir.join(path.value())
                } else {
                    let flat = module_dir.join(format!("{name}.rs"));
                    let nested = module_dir.join(&name).join("mod.rs");
                    match (flat.is_file(), nested.is_file()) {
                        (true, false) => flat,
                        (false, true) => nested,
                        _ => {
                            return Err(format!(
                                "missing or ambiguous BSIM4 module {name} under {}",
                                module_dir.display()
                            ));
                        }
                    }
                };
                source_writes(&path, visitor)?;
            }
            _ => {}
        }
    }
    Ok(())
}

fn instance_writes(path: &std::path::Path) -> Result<BTreeSet<String>, String> {
    let mut visitor = InstanceWrites::default();
    source_writes(path, &mut visitor)?;
    Ok(visitor.fields)
}

fn emit_instance_ownership(
    root: &std::path::Path,
    out: &mut String,
    fields: &[Field],
) -> Result<(), String> {
    let device = root.join("src/devices/bsim4");
    let phases = [
        ("SETUP_WRITES", instance_writes(&device.join("set.rs"))?),
        (
            "TEMPERATURE_WRITES",
            instance_writes(&device.join("temp.rs"))?,
        ),
        ("CHECK_WRITES", instance_writes(&device.join("check.rs"))?),
        ("LOAD_WRITES", instance_writes(&device.join("load.rs"))?),
    ];
    let known: BTreeSet<_> = fields
        .iter()
        .map(|field| rust_name(&field.c_name))
        .collect();
    for (stage, writes) in &phases {
        if let Some(unknown) = writes.difference(&known).next() {
            return Err(format!("{stage}: unknown instance member {unknown}"));
        }
    }
    // b4temp.c assigns both overlap capacitances unconditionally. A new
    // overlap needs review of whether preparation actually resets it on
    // every path; a conditional write is not enough to discard live state.
    let overlap: BTreeSet<_> = phases[3]
        .1
        .iter()
        .filter(|name| phases[..3].iter().any(|(_, writes)| writes.contains(*name)))
        .map(String::as_str)
        .collect();
    if overlap != BTreeSet::from(["cgdo", "cgso"]) {
        return Err(format!(
            "BSIM4 load/preparation overlap changed: {overlap:?}; review reset ownership"
        ));
    }
    let persistent: BTreeSet<_> = phases[3]
        .1
        .iter()
        .filter(|name| !phases[..3].iter().any(|(_, writes)| writes.contains(*name)))
        .cloned()
        .collect();
    out.push_str("\n#[rustfmt::skip]\nimpl Instance {\n");
    for (stage, writes) in &phases {
        writeln!(out, "    /// Scalar write set derived from the translated routine.\n    #[cfg(test)]\n    pub(in crate::devices) const {stage}: &[&str] = &[").map_err(|e| e.to_string())?;
        for field in fields
            .iter()
            .filter(|field| writes.contains(&rust_name(&field.c_name)))
        {
            writeln!(out, "        \"{}\",", field.c_name).map_err(|e| e.to_string())?;
        }
        out.push_str("    ];\n");
    }
    out.push_str("    /// Rebase persistent load state onto a fresh setup/temperature snapshot.\n    ///\n    /// Fields also written by preparation belong to that fresh snapshot.\n    pub(in crate::devices) const fn with_previous_load_state(&self, previous: &Self) -> Self {\n        Self {\n");
    for field in fields {
        let name = rust_name(&field.c_name);
        if field.kind == "String" {
            return Err(format!(
                "instance member {} needs explicit ownership review",
                field.c_name
            ));
        }
        let owner = if persistent.contains(&name) {
            "previous"
        } else {
            "self"
        };
        writeln!(out, "            {name}: {owner}.{name},").map_err(|e| e.to_string())?;
    }
    out.push_str("        }\n    }\n}\n");
    Ok(())
}

/// The generated `fields.rs` text.
pub(super) fn fields(
    root: &std::path::Path,
    header: &str,
    revision: &str,
) -> Result<String, String> {
    let header = super::ifparm::strip_comments(header)?;
    let instance = members(
        &header,
        "typedef struct sBSIM4instance\n{",
        "} BSIM4instance",
    )?;
    let size = members(&header, "struct bsim4SizeDependParam\n{", "};")?;
    let model = members(&header, "typedef struct sBSIM4model\n{", "} BSIM4model")?;
    for (label, fields, expected) in [
        ("instance", &instance, 370),
        ("size", &size, 224),
        ("model", &model, 1824),
    ] {
        if fields.len() != expected {
            return Err(format!(
                "bsim4def.h: {} {label} members, reviewed {expected}; review the header",
                fields.len()
            ));
        }
    }
    let mut out = format!(
        "// @generated by cargo xtask bsim4-schema; do not edit directly.\n\
         // Generated field facts (C member names and scalar types), not C\n\
         // implementation code. Source: ngspice {revision}, bsim4/bsim4def.h.\n\
         // Regenerate: cargo xtask bsim4-schema --source /path/to/ngspice\n\
         "
    );
    // Only the generated schema may retain these C-field spelling and
    // monolithic accessor patterns. The source policy verifies provenance.
    out.push_str(
        "#![allow(\n    non_snake_case,\n    clippy::struct_excessive_bools,\n    clippy::used_underscore_binding,\n    clippy::too_many_lines,\n    reason = \"generated C member spelling (including numeric underscore names), scalar given bits and exhaustive typed matches are preserved\"\n)]\n",
    );
    emit_struct(&mut out, "Model", "struct sBSIM4model", &model)?;
    emit_struct(&mut out, "SizeParam", "struct bsim4SizeDependParam", &size)?;
    emit_struct(&mut out, "Instance", "struct sBSIM4instance", &instance)?;
    emit_instance_ownership(root, &mut out, &instance)?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::{Field, InstanceWrites, emit_struct, instance_writes, item_writes, real_asks};

    #[test]
    fn schema_accessors_follow_native_roles_without_dropping_fields() {
        let fields = [
            Field {
                c_name: "BSIM4sample".into(),
                kind: "f64",
            },
            Field {
                c_name: "BSIM4selector".into(),
                kind: "i32",
            },
            Field {
                c_name: "BSIM4sampleGiven".into(),
                kind: "bool",
            },
        ];
        for (name, integer_access, named_access) in [
            ("Model", true, true),
            ("Instance", true, true),
            ("SizeParam", false, false),
        ] {
            let mut output = String::new();
            emit_struct(&mut output, name, name, &fields).unwrap();
            assert!(output.contains("pub(in crate::devices) sample: f64,"));
            assert!(output.contains("pub(in crate::devices) selector: i32,"));
            assert!(output.contains("pub(in crate::devices) sampleGiven: bool,"));
            assert_eq!(output.contains("fn real_mut("), named_access);
            assert_eq!(output.contains("fn flag_mut("), named_access);
            assert_eq!(output.contains("fn int_mut("), integer_access);
            assert!(!output.contains("allow(dead_code"));
        }
    }

    #[test]
    fn ownership_includes_methods_and_destructuring_without_reads_or_test_writes() {
        let source = r#"
            fn f(h: &mut Instance, other: &mut Other) {
                if h.read == 1 { h.a = 0; h.b += 1; f(&mut h.c); }
                /* h.fake = 0; */
                let _ = "h.fake = 0";
                (h.d, h.e) = (1, 2);
                [h.g, (*h).i] = [3, 4];
                Pair { left: h.j, right: h.k } = pair;
                other.not_an_instance = 0;
                fn nested(h: &mut Other) { h.shadowed = 0; }
            }
            mod nested { fn f(renamed: &mut super::Instance) { renamed.f = 1; } }
            impl Material {
                fn evaluate(&self, renamed: &mut Instance) {
                    renamed.l = 2;
                    [renamed.m, renamed.n] = [3, 4];
                }
                #[cfg(test)]
                fn witness(&self, h: &mut Instance) { h.test_method = 1; }
                fn diagnostics(&self) { let mut h = Instance::default(); h.local = 1; }
            }
            trait Physical {
                fn evaluate(&self, state: &mut Instance) { state.o = 0; }
            }
            #[cfg(test)]
            impl TestMaterial {
                fn evaluate(&self, h: &mut Instance) { h.test_impl = 1; }
            }
            #[cfg(test)] mod hidden { fn f(h: &mut Instance) { h.test_only = 1; } }
            #[cfg(test)] mod missing_test_file;
        "#;
        let syntax = syn::parse_file(source).unwrap();
        let mut visitor = InstanceWrites::default();
        let path = std::path::Path::new(".");
        item_writes(&syntax.items, path, path, &mut visitor).unwrap();
        let writes = visitor.fields;
        assert_eq!(
            writes.into_iter().collect::<Vec<_>>(),
            [
                "a", "b", "c", "d", "e", "f", "g", "i", "j", "k", "l", "m", "n", "o"
            ]
        );
    }

    #[test]
    fn generated_ownership_matches_every_production_write() {
        use std::collections::{BTreeMap, BTreeSet};
        let root = super::super::workspace_root().join("src/devices/bsim4");
        let text = std::fs::read_to_string(root.join("fields.rs")).unwrap();
        let syntax = syn::parse_file(&text).unwrap();
        let phases = BTreeMap::from([
            ("SETUP_WRITES", "set.rs"),
            ("TEMPERATURE_WRITES", "temp.rs"),
            ("CHECK_WRITES", "check.rs"),
            ("LOAD_WRITES", "load.rs"),
        ]);
        let mut seen = BTreeSet::new();
        for item in syntax.items {
            let syn::Item::Impl(implementation) = item else {
                continue;
            };
            for item in implementation.items {
                let syn::ImplItem::Const(table) = item else {
                    continue;
                };
                let name = table.ident.to_string();
                let Some(file) = phases.get(name.as_str()) else {
                    continue;
                };
                assert!(seen.insert(name.clone()), "duplicate table {name}");
                let syn::Expr::Reference(reference) = table.expr else {
                    panic!("{name} must be a reference to a member array");
                };
                let syn::Expr::Array(array) = *reference.expr else {
                    panic!("{name} must contain a member array");
                };
                let count = array.elems.len();
                let expected: BTreeSet<_> = array
                    .elems
                    .into_iter()
                    .map(|expression| {
                        let syn::Expr::Lit(syn::ExprLit {
                            lit: syn::Lit::Str(member),
                            ..
                        }) = expression
                        else {
                            panic!("{name} must contain C member names");
                        };
                        super::rust_name(&member.value())
                    })
                    .collect();
                assert_eq!(expected.len(), count, "duplicate member in {name}");
                let actual = instance_writes(&root.join(file)).unwrap();
                assert_eq!(actual, expected, "regenerate and review {name}");
            }
        }
        assert_eq!(
            seen.iter().map(String::as_str).collect::<BTreeSet<_>>(),
            phases.keys().copied().collect(),
            "missing generated ownership table"
        );
    }

    #[test]
    fn real_asks_keeps_case_aliases_and_discards_scaled_values() {
        let source = "
            case BSIM4_A:
            case BSIM4_ALIAS:
                value->rValue = model->BSIM4a;
                return OK;
            case BSIM4_SCALED:
                value->rValue = model->BSIM4b;
                value->rValue *= 2;
                return OK;
            case BSIM4_C:
                value->rValue = model->BSIM4c;
                return OK;
        ";
        assert_eq!(
            real_asks(source, "model->").unwrap(),
            [
                ("BSIM4_A".to_owned(), "BSIM4a".to_owned()),
                ("BSIM4_ALIAS".to_owned(), "BSIM4a".to_owned()),
                ("BSIM4_C".to_owned(), "BSIM4c".to_owned()),
            ]
        );
    }
}

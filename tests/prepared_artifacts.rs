//! Native parsing of prepared electrical snapshots, without a filesystem fallback.

use std::{fs, path::Path};

use ngspice_rs::netlist::{Parser, SourceLimits};
use ngspice_rs_preprocess::{
    Artifact, Cancellation, InputFormat, LibraryInput, Options, PreparedBundle, Provenance,
    Request, SourceInput, prepare,
};

fn bundle() -> anyhow::Result<PreparedBundle> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("source.cir");
    fs::write(
        &path,
        "Prepared divider\nV1 a 0 2\nR1 a b 1k\nR2 b 0 1k\n.op\n.end\n",
    )?;
    let bundle = prepare(
        &Request {
            format: InputFormat::NativeDeck,
            input: SourceInput::File(path),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )?;
    dir.close()?;
    Ok(bundle)
}

fn companion(name: &str, body: &str, dependencies: &[&str]) -> Artifact {
    Artifact {
        filename: name.into(),
        bytes: body.as_bytes().to_vec(),
        provenance: Provenance::Generated {
            sources: Vec::new(),
            source_id: Some(name.into()),
        },
        dependencies: dependencies.iter().map(|name| (*name).into()).collect(),
        required_code_models: Vec::new(),
        current_scalings: Vec::new(),
    }
}

#[test]
fn prepared_native_deck_is_parsed_after_source_removal() -> anyhow::Result<()> {
    let bundle = bundle()?;
    let parsed = Parser::new().parse_prepared_artifacts(&bundle, SourceLimits::default())?;
    assert_eq!(parsed.netlist.devices.len(), 3);
    assert_eq!(parsed.netlist.analyses.len(), 1);
    assert_eq!(parsed.netlist.path, Path::new("deck.cir"));
    assert_eq!(
        parsed.netlist.devices[0].location.path(),
        Path::new("deck.cir")
    );
    Ok(())
}

#[test]
fn generated_library_can_be_parsed_without_materializing_the_bundle() -> anyhow::Result<()> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("input.net");
    let library = dir.path().join("parts.lb");
    fs::write(
        &source,
        ".include parts.lb\nV1 a 0 2\nX1 a b CELL\nR2 b 0 1k\n.end\n",
    )?;
    fs::write(&library, ".subckt CELL p n\nR1 p n 1k\n.ends CELL\n")?;
    let bundle = prepare(
        &Request {
            format: InputFormat::SimplisDeck,
            input: SourceInput::File(source),
            libraries: vec![LibraryInput::Source(SourceInput::File(library))],
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )?;
    assert_eq!(bundle.companions.len(), 1);
    dir.close()?;
    let parsed = Parser::new().parse_prepared_artifacts(&bundle, SourceLimits::default())?;
    assert_eq!(parsed.netlist.subcircuits.len(), 1);
    let definition = &parsed.netlist.subcircuits[0];
    assert_eq!(
        definition.location.path(),
        Path::new(&bundle.companions[0].filename)
    );
    Ok(())
}

#[test]
fn prepared_companions_preserve_scope_and_transitive_identity() -> anyhow::Result<()> {
    let mut bundle = bundle()?;
    bundle.primary.bytes =
        b"Linked divider\nV1 a 0 2\n.include left.lib\n.include right.lib\n.op\n.end\n".to_vec();
    bundle.primary.dependencies = vec!["left.lib".into(), "right.lib".into()];
    bundle.companions = vec![
        companion("right.lib", "R2 b 0 1k\n", &[]),
        companion("left.lib", ".include shared.lib\n", &["shared.lib"]),
        companion("shared.lib", "R1 a b 1k\n", &[]),
    ];
    let parsed = Parser::new().parse_prepared_artifacts(&bundle, SourceLimits::default())?;
    assert_eq!(parsed.netlist.devices.len(), 3);
    assert_eq!(
        parsed.netlist.devices[1].location.path(),
        Path::new("shared.lib")
    );
    assert_eq!(
        parsed.netlist.devices[2].location.path(),
        Path::new("right.lib")
    );
    assert_eq!(parsed.netlist.includes.len(), 3);
    let mut invalid = bundle.clone();
    invalid.companions[1].dependencies.clear();
    assert!(
        Parser::new()
            .parse_prepared_artifacts(&invalid, SourceLimits::default())
            .is_err()
    );
    let mut invalid = bundle.clone();
    invalid.companions.pop();
    assert!(
        Parser::new()
            .parse_prepared_artifacts(&invalid, SourceLimits::default())
            .is_err()
    );
    Ok(())
}

#[test]
fn prepared_references_never_fall_back_to_disk() -> anyhow::Result<()> {
    let dir = tempfile::tempdir()?;
    let outside = dir.path().join("outside.lib");
    fs::write(&outside, "R1 a 0 1k\n")?;
    let mut bundle = bundle()?;
    for target in [
        outside.to_string_lossy().into_owned(),
        "../outside.lib".into(),
        "missing.lib".into(),
    ] {
        bundle.primary.bytes =
            format!("Invalid include\nV1 a 0 2\n.include \"{target}\"\n.op\n.end\n").into_bytes();
        let error = Parser::new()
            .parse_prepared_artifacts(&bundle, SourceLimits::default())
            .expect_err("undeclared artifact admitted");
        assert!(
            error.to_string().contains("undeclared prepared artifact"),
            "{error}"
        );
    }
    Ok(())
}

#[test]
fn prepared_repeated_visits_spend_shared_source_budget() -> anyhow::Result<()> {
    let mut bundle = bundle()?;
    bundle.primary.bytes =
        b"Repeated fragment\n.include parts.lib\n.include parts.lib\n.end\n".to_vec();
    bundle.primary.dependencies = vec!["parts.lib".into()];
    bundle.companions = vec![companion("parts.lib", "* empty fragment\n", &[])];
    let limits = SourceLimits {
        bytes: bundle.primary.bytes.len() + bundle.companions[0].bytes.len(),
        ..SourceLimits::default()
    };
    assert!(
        Parser::new()
            .parse_prepared_artifacts(&bundle, limits)
            .is_err()
    );
    Parser::new().parse_prepared_artifacts(&bundle, SourceLimits::default())?;
    Ok(())
}

#[test]
fn complete_model_library_is_inert_until_an_occurrence_binds_it() -> anyhow::Result<()> {
    use ngspice_rs::analysis::{AnalysisContext, AnalysisInput, config::RunConfig};
    use ngspice_rs::primitives::AnalysisKind;

    let mut bundle = bundle()?;
    bundle.primary.bytes =
        b"Model library divider\n.include parts.lib\nV1 in 0 2\nX1 in out cell\nR2 out 0 1k\n.op\n.end\n".to_vec();
    bundle.primary.dependencies = vec!["parts.lib".into()];
    bundle.companions = vec![companion(
        "parts.lib",
        ".model shared r(r={missing_outer})\n.model dormant d(is={missing})\n.model other npn(bf=100)\n.subckt cell p n\n.model shared r(r=1k)\nR1 p n shared\n.ends cell\n",
        &[],
    )];
    let parser = Parser::new();
    let parsed = parser.parse_prepared_artifacts(&bundle, SourceLimits::default())?;
    assert_eq!(parsed.netlist.models.len(), 3);
    let mut circuit = RunConfig::from_netlist(&parsed.netlist)?.circuit(&parsed.netlist)?;
    let plot = AnalysisInput::new(AnalysisKind::OperatingPoint)
        .resolve()?
        .run(&mut circuit, &AnalysisContext::default())?;
    assert_eq!(plot.value("v(out)", 0).unwrap().re, 1.);
    assert_eq!(plot.value("i(v1)", 0).unwrap().re, -0.001);

    bundle.primary.bytes =
        b"Active invalid model\n.include parts.lib\nV1 in 0 2\nR1 in 0 shared\n.op\n.end\n"
            .to_vec();
    let parsed = parser.parse_prepared_artifacts(&bundle, SourceLimits::default())?;
    let error = RunConfig::from_netlist(&parsed.netlist)
        .and_then(|config| config.circuit(&parsed.netlist))
        .unwrap_err();
    assert!(error.to_string().contains("missing_outer"), "{error}");
    Ok(())
}

//! Immutable electrical artifact namespace. No path is interpreted as a
//! filesystem path, and no source admission command runs in this mode.
use std::{
    collections::BTreeMap,
    path::{Path, PathBuf},
};

use ngspice_rs_preprocess::{Artifact, PreparedBundle, Provenance};

use crate::{
    netlist::ast::IncludeDirective,
    primitives::{SourceLoc, SpiceError, SpiceResult},
};

pub(super) struct PreparedSources<'a> {
    artifacts: BTreeMap<&'a str, &'a Artifact>,
}

impl<'a> PreparedSources<'a> {
    pub(super) fn new(bundle: &'a PreparedBundle) -> SpiceResult<Self> {
        let mut artifacts = BTreeMap::new();
        for artifact in bundle.artifacts() {
            let name = artifact.filename.as_str();
            // The producer's artifact contract uses a single portable name,
            // not a relative source path or an operating-system namespace.
            if name.is_empty()
                || matches!(name, "." | "..")
                || name.contains(['/', '\\', ':', '\0'])
                || artifacts.insert(name, artifact).is_some()
            {
                return Err(SpiceError::circuit(format!(
                    "invalid or duplicate prepared artifact {name:?}"
                )));
            }
        }
        Ok(Self { artifacts })
    }

    fn get(&self, path: &Path, location: &SourceLoc) -> SpiceResult<&Artifact> {
        path.to_str()
            .and_then(|name| self.artifacts.get(name).copied())
            .ok_or_else(|| {
                SpiceError::parse(
                    location.clone(),
                    format!("undeclared prepared artifact '{}'", path.display()),
                )
            })
    }

    pub(super) fn read(
        &self,
        path: &Path,
        remaining: usize,
        location: &SourceLoc,
    ) -> SpiceResult<(String, usize)> {
        let artifact = self.get(path, location)?;
        let bytes = artifact.bytes.len();
        if bytes > remaining {
            return Err(SpiceError::parse(
                location.clone(),
                "source byte work limit exceeded",
            ));
        }
        let text = std::str::from_utf8(&artifact.bytes).map_err(|error| {
            SpiceError::parse(
                location.clone(),
                format!("prepared artifact is not UTF-8: {error}"),
            )
        })?;
        let mut owned = String::new();
        owned.try_reserve_exact(bytes).map_err(|error| {
            SpiceError::parse(
                location.clone(),
                format!("allocating prepared artifact: {error}"),
            )
        })?;
        owned.push_str(text);
        Ok((owned, bytes))
    }

    pub(super) fn include(
        &self,
        parent: &Path,
        directive: &IncludeDirective,
    ) -> SpiceResult<PathBuf> {
        let target = Path::new(&directive.path);
        let source = self.get(parent, &directive.location)?;
        let child = self.get(target, &directive.location)?;
        if parent == target && directive.section.is_some() {
            // A selected section within one artifact is not an inter-artifact
            // edge. The shared resolver still checks section-level cycles.
            return Ok(target.to_path_buf());
        }
        let declared = match &child.provenance {
            Provenance::Generated {
                source_id: Some(id),
                ..
            } => source.dependencies.contains(id),
            _ => false,
        };
        if !declared {
            return Err(SpiceError::parse(
                directive.location.clone(),
                format!(
                    "undeclared prepared artifact dependency '{}' -> '{}'",
                    parent.display(),
                    target.display()
                ),
            ));
        }
        Ok(target.to_path_buf())
    }
}

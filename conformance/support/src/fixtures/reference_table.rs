//! Checked, reproducible numeric tables from independent native C captures.

use crate::ngspice::{self, Ngspice, OracleLimits, Scratch};
use std::{fmt::Write as _, fs, path::Path, time::Duration};

/// Resolve the exact ngspice 47 KLU oracle required by the BSIM fixtures.
///
/// # Errors
/// Returns an error if the requested executable is unavailable or incompatible.
pub fn ngspice47_klu(root: &Path, path: Option<&Path>) -> Result<Ngspice, String> {
    let mut limits = OracleLimits::default();
    limits.simulation.timeout = Duration::from_secs(30);
    let oracle = ngspice::locate(path, root, limits)?;
    let scratch = Scratch::new("reference-table-version")?;
    let version = oracle.run(scratch.path(), &["--version"])?;
    version.require_success("ngspice version")?;
    if oracle.version != "ngspice-47" || !version.transcript().contains("KLU Direct Linear Solver")
    {
        return Err(format!(
            "numeric reference requires ngspice 47 with KLU, got {}",
            oracle.version
        ));
    }
    Ok(oracle)
}

/// Parse one finite floating-point reference value.
///
/// # Errors
/// Malformed or nonfinite values are rejected.
pub fn scalar(text: &str) -> Result<f64, String> {
    let value = text
        .trim()
        .parse::<f64>()
        .map_err(|error| format!("invalid reference scalar {text:?}: {error}"))?;
    if !value.is_finite() {
        return Err(format!("nonfinite reference scalar {text:?}"));
    }
    Ok(value)
}

/// Extract exactly the requested number of named native print values.
///
/// # Errors
/// The native log has an unexpected number of matching assignments.
pub fn printed<'a>(log: &'a str, name: &str, count: usize) -> Result<Vec<&'a str>, String> {
    let values: Vec<_> = log
        .lines()
        .filter_map(|line| {
            let (key, value) = line.split_once('=')?;
            (key.trim() == name).then_some(value.trim())
        })
        .collect();
    if values.len() != count {
        return Err(format!(
            "expected {count} values for {name}, got {}\n{log}",
            values.len()
        ));
    }
    Ok(values)
}

/// Read rectangular whitespace-separated finite values.
///
/// # Errors
/// Empty, nonrectangular, nonnumeric or nonfinite tables are rejected.
pub fn numeric_rows(text: &str, width: usize) -> Result<Vec<Vec<f64>>, String> {
    if width == 0 {
        return Err("reference table needs at least one column".into());
    }
    let rows = text
        .lines()
        .enumerate()
        .map(|(index, line)| {
            let row: Vec<_> = line
                .split_whitespace()
                .map(scalar)
                .collect::<Result<_, _>>()?;
            if row.len() != width {
                return Err(format!(
                    "reference row {}: expected {width} columns, got {}",
                    index + 1,
                    row.len()
                ));
            }
            Ok(row)
        })
        .collect::<Result<Vec<_>, _>>()?;
    if rows.is_empty() {
        return Err("empty reference table".into());
    }
    Ok(rows)
}

/// Nondecreasing independent time samples, retaining repeated time points.
pub struct Samples {
    rows: Vec<Vec<f64>>,
}

impl Samples {
    /// Parse a finite table with time in its first column.
    ///
    /// # Errors
    /// Invalid shape or decreasing sample coordinates.
    pub fn parse(text: &str, width: usize) -> Result<Self, String> {
        let rows = numeric_rows(text, width)?;
        if width < 2 || rows.len() < 2 || rows.windows(2).any(|pair| pair[0][0] > pair[1][0]) {
            return Err("invalid transient sample axis".into());
        }
        Ok(Self { rows })
    }

    /// Number of dependent columns, excluding the independent time coordinate.
    #[must_use = "the returned width identifies the number of dependent sample columns"]
    pub fn width(&self) -> usize {
        self.rows[0].len() - 1
    }

    /// Interpolate between the adjacent native samples, preserving the
    /// separate multiply/add roundings of the original reference capture.
    ///
    /// # Errors
    /// Nonfinite or out-of-range time, or unrepresentable interpolation.
    pub fn at(&self, time: f64) -> Result<Vec<f64>, String> {
        let rows = &self.rows;
        if !time.is_finite() {
            return Err("nonfinite reference time".into());
        }
        let index = rows.partition_point(|row| row[0] < time);
        if index == 0 && (rows[0][0] - time).abs().to_bits() == 0 {
            return Ok(rows[0][1..].to_vec());
        }
        if index == 0 || index == rows.len() {
            return Err(format!("reference does not bracket {time:e}"));
        }
        let (left, right) = (&rows[index - 1], &rows[index]);
        let span = right[0] - left[0];
        if !span.is_finite() || span <= 0. {
            return Err(format!("invalid reference bracket at {time:e}"));
        }
        let fraction = (time - left[0]) / span;
        left[1..]
            .iter()
            .zip(&right[1..])
            .map(|(&a, &b)| {
                let delta = fraction * (b - a);
                let value = a + delta;
                if !value.is_finite() {
                    return Err(format!("nonfinite interpolation at {time:e}"));
                }
                Ok(value)
            })
            .collect()
    }
}

/// One isolated native simulation and its captured output files.
pub struct Capture {
    scratch: Scratch,
    stdout: String,
}

impl Capture {
    /// Execute a deck inside an automatically cleaned scratch directory.
    ///
    /// # Errors
    /// Scratch setup, process errors, nonzero exit, or invalid native output.
    pub fn run(oracle: &Ngspice, deck: &str, tag: &str) -> Result<Self, String> {
        let scratch = Scratch::new(tag)?;
        fs::write(scratch.path().join("reference.cir"), deck).map_err(|error| error.to_string())?;
        let result = oracle.run(scratch.path(), &["-b", "-n", "reference.cir"])?;
        result.require_success(tag)?;
        if String::from_utf8_lossy(&result.stderr).contains("Error") {
            return Err(result.transcript());
        }
        let stdout = String::from_utf8(result.stdout).map_err(|error| error.to_string())?;
        Ok(Self { scratch, stdout })
    }

    /// Native stdout for scalar print captures.
    #[must_use = "the returned output contains native print results"]
    pub fn stdout(&self) -> &str {
        &self.stdout
    }

    /// Read a named output file from the isolated capture.
    ///
    /// # Errors
    /// Returns an error for missing, unreadable or non-UTF-8 output.
    pub fn read(&self, file: &str) -> Result<String, String> {
        let path = self.scratch.path().join(file);
        fs::read_to_string(&path).map_err(|error| format!("{}: {error}", path.display()))
    }
}

/// Append the textual case identity and exact round-trippable numeric values.
///
/// # Errors
/// Nonfinite output or formatting failure.
pub fn row(
    table: &mut String,
    key: &str,
    values: impl IntoIterator<Item = f64>,
) -> Result<(), String> {
    table.push_str(key);
    for value in values {
        if !value.is_finite() {
            return Err(format!("{key}: nonfinite reference output"));
        }
        write!(table, " {value:.17e}").map_err(|error| error.to_string())?;
    }
    table.push('\n');
    Ok(())
}

/// Compare ordered tables bitwise, retaining signed zero and exact textual
/// keys. The header lines are compared verbatim.
///
/// # Errors
/// Header, key, shape or binary64 value differences; invalid finite values.
pub fn check_table(
    expected: &str,
    actual: &str,
    headers: usize,
    keys: usize,
) -> Result<(), String> {
    let mut expected = expected.lines();
    let mut actual = actual.lines();
    for _ in 0..headers {
        let header = expected.next().ok_or("missing committed header")?;
        if !header.starts_with('#') || actual.next() != Some(header) {
            return Err("reference header differs".into());
        }
    }
    let mut expected = expected.peekable();
    if expected.peek().is_none() {
        return Err("empty committed reference table".into());
    }
    for (index, want) in expected.enumerate() {
        let got = actual
            .next()
            .ok_or_else(|| format!("missing generated row {}", index + 1))?;
        let want = want.split_whitespace().collect::<Vec<_>>();
        let got = got.split_whitespace().collect::<Vec<_>>();
        if want.len() != got.len() || want.len() <= keys || want[..keys] != got[..keys] {
            return Err(format!("row {} width or key differs", index + 1));
        }
        for (col, (&want, &got)) in want.iter().zip(&got).enumerate().skip(keys) {
            let (want, got) = (scalar(want)?, scalar(got)?);
            if want.to_bits() != got.to_bits() {
                return Err(format!(
                    "row {}, column {}: {want:.17e} != {got:.17e}",
                    index + 1,
                    col + 1
                ));
            }
        }
    }
    if actual.next().is_some() {
        return Err("extra generated rows".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_comparison_preserves_headers_keys_and_signed_zero() {
        let expected = "# a\n# b\n3.2 1 -0.0 2.0\n";
        assert!(check_table(expected, "# a\n# b\n3.2 1 -0 2e0\n", 2, 1).is_ok());
        assert!(check_table("# a\n1 -0.0 2\n", "# a\n1 -0 2e0\n", 1, 0).is_ok());
        assert!(check_table("# a\n# b\n", "# a\n# b\n", 2, 1).is_err());
        for malformed in [
            "# changed\n# b\n3.2 1 -0 2\n",
            "# a\n# b\n3.2.2 1 -0 2\n",
            "# a\n# b\n3.2 1 -0\n",
            "# a\n# b\n3.2 1 -0 NaN\n",
            "# a\n# b\n",
            "# a\n# b\n3.2 1 -0 2\n3.2 1 -0 2\n",
            "# a\n# b\n3.2 1 -0 2.0000000000000004\n",
            "# a\n# b\n3.2 1 0 2\n",
        ] {
            assert!(
                check_table(expected, malformed, 2, 1).is_err(),
                "{malformed}"
            );
        }
        assert!(check_table("# a\n3.2\n", "# a\n3.2\n", 1, 1).is_err());
    }

    #[test]
    fn samples_validate_shape_and_interpolate_repeated_coordinates() -> Result<(), String> {
        let samples = Samples::parse("0 1 2\n1 3 6\n1 4 8\n2 5 10", 3)?;
        assert_eq!(samples.width(), 2);
        assert!(Samples::parse("0\n1", 1).is_err());
        assert_eq!(samples.at(0.)?, [1., 2.]);
        assert_eq!(samples.at(1.)?, [3., 6.]);
        assert_eq!(samples.at(1.5)?, [4.5, 9.]);
        assert_eq!(samples.at(2.)?, [5., 10.]);
        for time in [-1., 3., f64::NAN, f64::INFINITY] {
            assert!(samples.at(time).is_err());
        }
        for input in ["0 1 2\n1 3", "0 1 2\n-1 3 4", "0 1 2\n1 nan 4", ""] {
            assert!(Samples::parse(input, 3).is_err(), "{input}");
        }
        Ok(())
    }
}

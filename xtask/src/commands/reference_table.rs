//! Shared checked parsing of independent native reference output.
use ngspice_conformance::ngspice::Scratch;
use std::fs;

pub(super) fn scalar(text: &str) -> Result<f64, String> {
    let value = text
        .trim()
        .parse::<f64>()
        .map_err(|error| format!("invalid reference scalar {text:?}: {error}"))?;
    if !value.is_finite() {
        return Err(format!("nonfinite reference scalar {text:?}"));
    }
    Ok(value)
}

pub(super) fn printed<'a>(log: &'a str, name: &str, count: usize) -> Result<Vec<&'a str>, String> {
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

pub(super) fn numeric_rows(text: &str, width: usize) -> Result<Vec<Vec<f64>>, String> {
    if width == 0 {
        return Err("reference table needs at least one column".into());
    }
    let rows = text
        .lines()
        .map(|line| {
            let values = line
                .split_whitespace()
                .map(scalar)
                .collect::<Result<Vec<_>, _>>()?;
            if values.len() != width {
                return Err(format!("expected {width} finite columns: {line}"));
            }
            Ok(values)
        })
        .collect::<Result<Vec<_>, String>>()?;
    if rows.is_empty() {
        return Err("empty reference table".into());
    }
    Ok(rows)
}
pub(super) fn read(
    scratch: &Scratch,
    file: &str,
    width: usize,
    count: Option<usize>,
) -> Result<Vec<Vec<f64>>, String> {
    let path = scratch.path().join(file);
    let text = fs::read_to_string(&path).map_err(|error| format!("{}: {error}", path.display()))?;
    let rows = numeric_rows(&text, width)?;
    if count.is_some_and(|count| rows.len() != count) {
        return Err(format!(
            "{}: unexpected sample count {}",
            path.display(),
            rows.len()
        ));
    }
    if rows.windows(2).any(|pair| pair[0][0] >= pair[1][0]) {
        return Err(format!("{}: nonincreasing sample axis", path.display()));
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sample_reader_checks_dimensions_count_and_axis() -> Result<(), String> {
        let scratch = Scratch::new("reference-table-test")?;
        let path = scratch.path().join("samples.tsv");
        for (text, width, count) in [
            ("0 1\n0 2\n", 2, None),
            ("1 2\n0 1\n", 2, None),
            ("0 1\n1 NaN\n", 2, None),
            ("0 1\n1 2\n", 3, None),
            ("0 1\n1 2\n", 2, Some(3)),
        ] {
            fs::write(&path, text).map_err(|error| error.to_string())?;
            assert!(read(&scratch, "samples.tsv", width, count).is_err());
        }
        fs::write(&path, "0 1\n1 2\n").map_err(|error| error.to_string())?;
        assert_eq!(
            read(&scratch, "samples.tsv", 2, Some(2))?,
            vec![vec![0., 1.], vec![1., 2.]]
        );
        assert!(numeric_rows("", 2).is_err());
        assert!(numeric_rows("\n", 0).is_err());
        assert_eq!(printed("x=1\nxy=2\nx = 3\n", "x", 2)?, ["1", "3"]);
        assert!(printed("x=1\n", "x", 2).is_err());
        Ok(())
    }
}

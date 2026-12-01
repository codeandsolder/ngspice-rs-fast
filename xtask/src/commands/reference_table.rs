//! Finite numeric rows and interpolation for independent C oracle captures.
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
        return Err("reference table requires at least one column".to_owned());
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
        return Err("empty reference table".to_owned());
    }
    Ok(rows)
}

pub(super) fn samples(text: &str, width: usize) -> Result<Vec<Vec<f64>>, String> {
    let rows = numeric_rows(text, width)?;
    if rows.len() < 2 || rows.windows(2).any(|pair| pair[0][0] > pair[1][0]) {
        return Err("invalid transient sample axis".to_owned());
    }
    Ok(rows)
}

/// Interpolate previously validated sample rows at a physical time. Keep the
/// two arithmetic roundings separate to reproduce the original oracle captures.
pub(super) fn interpolate(data: &[Vec<f64>], time: f64) -> Result<Vec<f64>, String> {
    let index = data.partition_point(|row| row[0] < time);
    if index == 0 || index == data.len() {
        return Err(format!("reference does not bracket {time:e}"));
    }
    let (left, right) = (&data[index - 1], &data[index]);
    let fraction = (time - left[0]) / (right[0] - left[0]);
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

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

/// Rectangular, finite sample rows with a nondecreasing physical time axis.
pub(super) struct Samples {
    rows: Vec<Vec<f64>>,
    width: usize,
}

impl Samples {
    pub(super) fn parse(text: &str, width: usize) -> Result<Self, String> {
        let rows = numeric_rows(text, width)?;
        if width < 2 || rows.len() < 2 || rows.windows(2).any(|pair| pair[0][0] > pair[1][0]) {
            return Err("invalid transient sample axis".to_owned());
        }
        Ok(Self { rows, width })
    }

    pub(super) const fn width(&self) -> usize {
        self.width - 1
    }

    /// Interpolate between adjacent adaptive samples. Select the first sample
    /// at an exact duplicate time, as the original oracle's lower-bound search
    /// did. Keep the two arithmetic roundings separate.
    pub(super) fn at(&self, time: f64) -> Result<Vec<f64>, String> {
        let data = &self.rows;
        if !time.is_finite() {
            return Err("nonfinite reference time".to_owned());
        }
        let index = data.partition_point(|row| row[0] < time);
        if index == 0 && (data[0][0] - time).abs().to_bits() == 0 {
            return Ok(data[0][1..].to_vec());
        }
        if index == 0 || index == data.len() {
            return Err(format!("reference does not bracket {time:e}"));
        }
        let (left, right) = (&data[index - 1], &data[index]);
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sample_shape_axis_and_bounds_are_checked() -> Result<(), String> {
        let data = Samples::parse("0 1 2\n1 3 6\n1 4 8\n2 5 10", 3)?;
        assert_eq!(data.width(), 2);
        assert_eq!(data.at(0.)?, [1., 2.]);
        assert_eq!(data.at(1.)?, [3., 6.]);
        assert_eq!(data.at(1.5)?, [4.5, 9.]);
        assert_eq!(data.at(2.)?, [5., 10.]);
        for time in [-1., 3., f64::NAN, f64::INFINITY] {
            assert!(data.at(time).is_err());
        }
        for input in ["0 1 2\n1 3", "0 1 2\n-1 3 4", "0 1 2\n1 nan 4", ""] {
            assert!(Samples::parse(input, 3).is_err(), "{input}");
        }
        assert!(Samples::parse("0\n1", 1).is_err());
        Ok(())
    }
}

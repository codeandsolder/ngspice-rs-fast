//! Source-level model retention independent of physical model lookup.
//!
//! For Q/M the reference front end counts leading words before a setter or flag
//! (and removes a positional BJT area). This precedes physical model lookup,
//! so neither visible declarations nor node aliases participate here.
//! R/C/L use the fixed terminal count and the resistor-only leading-value rule.
//! Reference: `inpcom.c`, `get_number_terminals` and `get_model_name`.

const fn identifier_char(byte: u8) -> bool {
    byte.is_ascii_alphanumeric() || byte == b'_'
}

fn has_identifier(word: &str, identifier: &str) -> bool {
    word.match_indices(identifier).any(|(start, _)| {
        let bytes = word.as_bytes();
        let end = start + identifier.len();
        (start == 0 || !identifier_char(bytes[start - 1]))
            && bytes.get(end).is_none_or(|&byte| !identifier_char(byte))
    })
}

/// The reference removes whitespace next to equals signs and arithmetic
/// separators inside braced expressions before counting instance words.
fn compact_setters(raw: &str) -> String {
    let mut result = String::with_capacity(raw.len());
    let mut braces = 0_usize;
    let mut pending_space = false;
    let mut previous_separator = false;
    for ch in raw.chars() {
        if ch.is_ascii_whitespace() {
            pending_space = true;
            continue;
        }
        let separator = ch == '=' || (braces != 0 && "+-*/()<>?:|&^!%\\,".contains(ch));
        if pending_space && !previous_separator && !separator && !result.is_empty() {
            result.push(' ');
        }
        result.push(ch);
        match ch {
            '{' => braces += 1,
            '}' => braces = braces.saturating_sub(1),
            _ => {}
        }
        pending_space = false;
        previous_separator = separator;
    }
    result
}

/// `gettok_instance` stops at parentheses without consuming them. The source
/// counter is bounded, so an empty word at a parenthesis cannot loop forever.
fn instance_words(mut raw: &str) -> impl Iterator<Item = &str> {
    std::iter::from_fn(move || {
        raw = raw.trim_start_matches(|ch: char| ch.is_ascii_whitespace());
        if raw.is_empty() {
            return None;
        }
        let end = raw
            .find(|ch: char| ch.is_ascii_whitespace() || matches!(ch, '(' | ')'))
            .unwrap_or(raw.len());
        let (word, rest) = raw.split_at(end);
        raw = rest;
        Some(word)
    })
}

fn mos_model_word(raw: &str) -> Option<usize> {
    let mut count = 0_usize;
    for word in instance_words(raw).take(20) {
        if count > 4
            && (word.contains('=')
                || ["off", "tnodeout", "thermal"]
                    .iter()
                    .any(|identifier| has_identifier(word, identifier)))
        {
            break;
        }
        count += 1;
    }
    // Count includes the instance name and model. The reference returns the
    // terminal count, then skips the instance name as well.
    count.checked_sub(1)
}

fn bjt_model_word(raw: &str) -> Option<usize> {
    let mut words = Vec::with_capacity(12);
    let mut flags = 0;
    for word in instance_words(raw).take(12) {
        if has_identifier(word, "off") {
            flags += 1;
        }
        if word.contains('=') || word.starts_with('{') {
            break;
        }
        words.push(word);
    }
    let last = words.len().checked_sub(1)?;
    let first = last.checked_sub(flags)?;
    let area = (first..=last).any(|index| {
        !words[index].is_empty()
            && !words[index]
                .bytes()
                .any(|byte| byte.is_ascii_alphabetic() || byte == b',')
            && index
                .checked_sub(1)
                .is_some_and(|previous| !words[previous].contains(','))
    });
    first.checked_sub(usize::from(area))
}

/// The source pruner uses C-locale strtod's *end pointer*, not the
/// permissive SPICE value grammar (which also accepts D exponents and
/// arbitrary trailing unit letters). No floating-point conversion is needed.
fn numeric_prefix_len(word: &str) -> Option<usize> {
    let sign = usize::from(word.starts_with(['+', '-']));
    let unsigned = &word[sign..];
    if unsigned.starts_with("infinity") {
        return Some(sign + "infinity".len());
    }
    if unsigned.starts_with("inf") {
        return Some(sign + "inf".len());
    }
    if let Some(tail) = unsigned.strip_prefix("nan") {
        let payload = tail.strip_prefix('(').and_then(|tail| {
            let end = tail.find(')')?;
            tail[..end].bytes().all(identifier_char).then_some(end + 2)
        });
        return Some(sign + 3 + payload.unwrap_or(0));
    }
    let bytes = word.as_bytes();
    if unsigned.starts_with("0x")
        && let Some(end) = mantissa_end(bytes, sign + 2, u8::is_ascii_hexdigit)
    {
        return Some(exponent_end(bytes, end, b'p'));
    }
    mantissa_end(bytes, sign, u8::is_ascii_digit).map(|end| exponent_end(bytes, end, b'e'))
}

fn mantissa_end(bytes: &[u8], start: usize, digit: impl Fn(&u8) -> bool) -> Option<usize> {
    let integer = bytes[start..].iter().take_while(|byte| digit(byte)).count();
    let mut end = start + integer;
    let fraction = if bytes.get(end) == Some(&b'.') {
        end += 1;
        bytes[end..].iter().take_while(|byte| digit(byte)).count()
    } else {
        0
    };
    (integer != 0 || fraction != 0).then_some(end + fraction)
}

fn exponent_end(bytes: &[u8], mantissa: usize, marker: u8) -> usize {
    if bytes.get(mantissa) != Some(&marker) {
        return mantissa;
    }
    let start = mantissa + 1 + usize::from(matches!(bytes.get(mantissa + 1), Some(b'+' | b'-')));
    let count = bytes[start..]
        .iter()
        .take_while(|byte| byte.is_ascii_digit())
        .count();
    if count == 0 { mantissa } else { start + count }
}

/// Only the specific scale/unit suffixes recognized in `is_a_modelname`
/// make a numeric prefix a value rather than a potential model name.
fn is_model_name(word: &str) -> bool {
    if word.is_empty() || word.contains('=') || word.starts_with(['{', '*', '^', '@', '\\', '\'']) {
        return false;
    }
    if word.starts_with(|ch: char| ch.is_ascii_alphabetic()) {
        return true;
    }
    let Some(prefix) = numeric_prefix_len(word) else {
        return true;
    };
    let suffix = &word[prefix..];
    let suffix = if suffix.starts_with("meg") || suffix.starts_with("mil") {
        &suffix[3..]
    } else if suffix.starts_with(['t', 'g', 'k', 'u', 'n', 'p', 'f', 'a', 'm']) {
        &suffix[1..]
    } else {
        suffix
    };
    let suffix = ["ohms", "farad", "henry", "f", "h"]
        .iter()
        .find_map(|unit| suffix.strip_prefix(unit))
        .unwrap_or(suffix);
    !suffix.is_empty()
}

/// The reference source counter returns a model-word index including
/// the instance name. It is not a physical terminal count.
pub(super) fn transistor_model_word(raw: &str, designator: char) -> Option<usize> {
    let compact = compact_setters(&raw.to_ascii_lowercase());
    match designator {
        'q' => bjt_model_word(&compact),
        'm' => mos_model_word(&compact),
        _ => None,
    }
}

pub(super) fn reference(raw: &str, designator: char) -> Option<String> {
    let mut words = raw.split_ascii_whitespace();
    let candidate = match designator {
        'q' | 'm' => {
            let index = transistor_model_word(raw, designator)?;
            // The reference extracts this word from the original card, not
            // the temporary whitespace-compacted counter input.
            if index < 2 {
                return None;
            }
            words.nth(index)?
        }
        'r' | 'c' | 'l' => {
            let first = words.nth(3)?;
            // Only R skips a leading word beginning with a sign or digit.
            // In particular a braced scalar does not retain the next model.
            if designator == 'r'
                && first.starts_with(|ch: char| ch.is_ascii_digit() || matches!(ch, '+' | '-'))
            {
                words.next()?
            } else {
                first
            }
        }
        _ => return None,
    };
    let name = candidate.to_ascii_lowercase();
    is_model_name(&name).then_some(name)
}

#[cfg(test)]
mod tests {
    use super::{is_model_name, numeric_prefix_len, reference};

    #[test]
    fn q_retention_is_independent_of_declarations() {
        for (card, expected) in [
            ("Q1 C B E QM", Some("qm")),
            ("q1 c b e sub qm", Some("qm")),
            ("q1 c b e first second", Some("second")),
            ("q1 c b e qm 2", Some("qm")),
            ("q1 c b e qm 2 off", Some("qm")),
            ("q1 c b e qm {2}", Some("qm")),
            ("q1 c b e qm 2m", None),
            ("q1 c b e qm m 2", Some("m")),
            ("q1 c b e qm m = 2", Some("qm")),
            ("q1 c b e off", Some("e")),
            ("q1 c b e qm ic=0.1,0.2", Some("qm")),
        ] {
            assert_eq!(reference(card, 'q').as_deref(), expected, "{card}");
        }
    }

    #[test]
    fn m_retention_is_independent_of_declarations_and_bins() {
        for (card, expected) in [
            ("M1 D G S B NM", Some("nm")),
            ("m1 d g s first second w=1u l=1u", Some("second")),
            ("m1 d g s b nm w = 1u l = 1u", Some("nm")),
            ("m1 d g s b nm w 1u l 1u", None),
            ("m1 d g s b nm off", Some("nm")),
            ("m1 d g s b x1:nm l={a + b}", Some("x1:nm")),
            ("m1 d g s b t1 t2 t3 nm w=1u", Some("nm")),
        ] {
            assert_eq!(reference(card, 'm').as_deref(), expected, "{card}");
        }
    }

    #[test]
    fn source_model_names_use_c_number_boundaries_not_spice_values() {
        for (word, prefix, model) in [
            ("12", Some(2), false),
            ("12d3", Some(2), true),
            ("12v", Some(2), true),
            ("1e-3", Some(4), false),
            ("1e+", Some(1), true),
            ("0x1.fp+2", Some(8), false),
            ("0xg", Some(1), true),
            ("1megohms", Some(1), false),
            ("1megohm", Some(1), true),
            ("2ufarad", Some(1), false),
            ("2ufoo", Some(1), true),
            ("+inf", Some(4), false),
            ("-nan(tag)", Some(9), false),
            ("-nan(bad-tag)", Some(4), true),
            ("é", None, true),
            (".", None, true),
            ("", None, false),
        ] {
            assert_eq!(numeric_prefix_len(word), prefix, "{word}");
            assert_eq!(is_model_name(word), model, "{word}");
        }
    }

    #[test]
    fn passive_retention_precedes_value_literalization() {
        for designator in ['r', 'c', 'l'] {
            for (tail, expected) in [
                ("dm", Some("dm")),
                ("dm 2k", Some("dm")),
                ("dm {value}", Some("dm")),
                ("2k dm", (designator == 'r').then_some("dm")),
                ("-2k dm", (designator == 'r').then_some("dm")),
                ("+2k dm", (designator == 'r').then_some("dm")),
                ("{value} dm", None),
                (".5 dm", None),
                ("2k", None),
                ("tc1=0", None),
            ] {
                let card = format!("{designator}1 a b {tail}");
                assert_eq!(reference(&card, designator).as_deref(), expected, "{card}");
            }
        }
    }

    #[test]
    fn malformed_counts_are_bounded() {
        for card in ["q1", "q1 off", "q1 (", "q1 c b e ("] {
            let _ = reference(card, 'q');
        }
        for card in ["m1", "m1 (", "m1 d g s b ("] {
            let _ = reference(card, 'm');
        }
    }
}

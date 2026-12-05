//! Source-level model retention for variable-port Q/M cards.
//!
//! The reference front end counts the leading words before a setter or flag
//! (and removes a positional BJT area). This precedes physical model lookup,
//! so neither visible declarations nor node aliases participate here.
//! Reference: inpcom.c, get_number_terminals/get_model_name.

use crate::primitives::parse_spice_number;

fn identifier_char(byte: u8) -> bool {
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

/// gettok_instance stops at parentheses without consuming them. The source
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

pub(super) fn reference(raw: &str, designator: char) -> Option<String> {
    let compact = compact_setters(&raw.to_ascii_lowercase());
    let index = match designator {
        'q' => bjt_model_word(&compact),
        'm' => mos_model_word(&compact),
        _ => None,
    }?;
    // get_model_name extracts the indicated word from the original card,
    // rather than the temporary whitespace-compacted counter input.
    let name = raw.split_ascii_whitespace().nth(index)?;
    if index < 2
        || name.contains('=')
        || name.starts_with(['{', '*', '^', '@', '\\', '\''])
        || (!name.starts_with(|ch: char| ch.is_ascii_alphabetic())
            && parse_spice_number(name).is_some())
    {
        return None;
    }
    Some(name.to_ascii_lowercase())
}

#[cfg(test)]
mod tests {
    use super::reference;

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
    fn malformed_counts_are_bounded() {
        for card in ["q1", "q1 off", "q1 (", "q1 c b e ("] {
            let _ = reference(card, 'q');
        }
        for card in ["m1", "m1 (", "m1 d g s b ("] {
            let _ = reference(card, 'm');
        }
    }
}

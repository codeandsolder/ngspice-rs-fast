//! Bounded Q/M instance grammars from `inp2q.c`, `inp2m.c`, `bjt/bjt.c`
//! and `mos1/mos1.c`. The declaration index follows C's earliest-model terminal
//! scan, including forward references and node/model-name collisions. It does
//! not select or validate a model backend or inject ports/defaults. An `M`
//! card also recognises a binned reference: a name with no declaration of its
//! own but a declared `<name>.<digits>` model, as `inp2m.c` falls back to
//! `INPgetModBin` and `subckt.c` uses `model_name_match`. Which bin (if any)
//! applies is decided later by `devices::models::ModelResolver`.

use winnow::Parser as _;
use winnow::combinator::{alt, cut_err, opt, peek, repeat};
use winnow::token::any;

use crate::netlist::ast::{DeviceInstance, ParameterAssignment};
use crate::netlist::token::{Token, TokenKind};

use super::grammar::{Input, ParsedCard, Result, gap};
use super::syntax::{
    assignment, canonical_node, equals, leading_value, malformed, name, named, named_device, value,
};

type Connections<'a> = (Vec<&'a Token>, &'a Token);

/// A positioned candidate split, independent of which model table is used.
#[derive(Clone, Copy)]
struct Candidate<'a> {
    terminals: &'a [Token],
    model: &'a Token,
    setters: &'a [Token],
}

impl<'a> Candidate<'a> {
    fn at(arguments: &'a [Token], ports: usize) -> Option<Self> {
        let (terminals, rest) = arguments.split_at_checked(ports)?;
        let (model, setters) = rest.split_first()?;
        (terminals.iter().all(Token::is_name_like) && model.is_name_like()).then_some(Self {
            terminals,
            model,
            setters,
        })
    }

    fn instance(
        self,
        card: &crate::netlist::card::RawCard,
        name: String,
        designator: char,
        auto_gnd: bool,
        parameters: Vec<ParameterAssignment>,
    ) -> DeviceInstance {
        DeviceInstance {
            code_ports: Vec::new(),
            name,
            designator,
            nodes: self
                .terminals
                .iter()
                .map(|node| canonical_node(node, auto_gnd))
                .collect(),
            model: Some(self.model.text.to_ascii_lowercase()),
            parameters,
            location: card.location.clone(),
        }
    }

    fn parse(self, input: &mut Input<'a>, name: String, designator: char) -> Result<ParsedCard> {
        input.input = winnow::stream::TokenSlice::new(self.setters);
        let parameters = parameters(input, designator)?;
        Ok(ParsedCard::Device(self.instance(
            input.state.card,
            name,
            designator,
            input.state.auto_gnd,
            parameters,
        )))
    }
}

pub(super) fn transistor_card<'a>(input: &mut Input<'a>) -> Result<ParsedCard> {
    let (instance, designator) = named_device("qm").parse_next(input)?;
    cut_err(|input: &mut Input<'a>| {
        let (nodes, _) = if designator == 'q' {
            bjt_connections(input)?
        } else {
            mos_connections(input)?
        };
        let candidate = Candidate::at(input.state.card.arguments(), nodes.len())
            .ok_or_else(|| malformed(input, "invalid positioned transistor candidate"))?;
        candidate.parse(input, instance.text.to_ascii_lowercase(), designator)
    })
    .parse_next(input)
}

fn is_declared_model(input: &Input<'_>, token: &Token) -> bool {
    token.is_name_like()
        && input
            .state
            .declared_models
            .contains(&token.text, input.state.card.designator() == Some('m'))
}

fn declared_model<'a>(input: &mut Input<'a>) -> Result<&'a Token> {
    let token = peek(name("declared model name")).parse_next(input)?;
    if !is_declared_model(input, token) {
        return Err(malformed(
            input,
            "expected a model declared before .end (forward declarations are allowed)",
        ));
    }
    // inpcom.c's inp_get_number_terminals assumes BJT model names contain an
    // alphabetic character, so a purely numeric name is not a supported Q form.
    if input.state.card.designator() == Some('q')
        && !token.text.bytes().any(|byte| byte.is_ascii_alphabetic())
    {
        return Err(malformed(
            input,
            "BJT model name must contain an ASCII alphabetic character",
        ));
    }
    // Numeric-looking model references are outside the bounded identifier
    // grammar. In particular, ngspice-47+ rejects Q models named 123 or 123n
    // during its front-end preprocessing, before terminal binding.
    if token.number().is_some() {
        return Err(gap(input, "numeric-looking transistor model names"));
    }
    any.parse_next(input)
}

fn bjt_connections<'a>(input: &mut Input<'a>) -> Result<Connections<'a>> {
    let (collector, base, emitter) = (
        name("collector terminal"),
        name("base terminal"),
        name("emitter terminal"),
    )
        .parse_next(input)?;
    let mut nodes = vec![collector, base, emitter];
    let candidate = peek(name("BJT model name or substrate terminal")).parse_next(input)?;
    // INP2Q recognises a declared model as soon as the first three ports exist.
    if !is_declared_model(input, candidate) {
        nodes.push(name("substrate terminal").parse_next(input)?);
        // VBIC's fifth/thermal terminal is deliberately outside this grammar.
        if input
            .input
            .get(1)
            .is_some_and(|token| is_declared_model(input, token))
            && input
                .input
                .first()
                .is_some_and(|token| !is_declared_model(input, token))
        {
            return Err(gap(input, "BJT fifth/thermal terminal syntax"));
        }
    }
    let model = declared_model(input)?;
    // Keep an omitted substrate omitted; INP2Q's implicit ground is elaboration.
    Ok((nodes, model))
}

fn mos_connections<'a>(input: &mut Input<'a>) -> Result<Connections<'a>> {
    let (drain, gate, source) = (
        name("drain terminal"),
        name("gate terminal"),
        name("source terminal"),
    )
        .parse_next(input)?;
    let candidate = peek(name("bulk terminal")).parse_next(input)?;
    // C scans from the third port (for VDMOS), so a declared model at this slot
    // cannot be silently treated as a bulk node for an ordinary MOS instance.
    if is_declared_model(input, candidate) {
        return Err(malformed(
            input,
            "expected bulk terminal before the MOS model (three-terminal VDMOS is not supported)",
        ));
    }
    let bulk = name("bulk terminal").parse_next(input)?;
    let candidate = peek(name("MOS model name")).parse_next(input)?;
    if !is_declared_model(input, candidate) {
        // C's SOI/HiSIM/thermal variants can take 5–7 ports; retain a loud gap.
        if input
            .input
            .iter()
            .skip(1)
            .take(3)
            .any(|token| is_declared_model(input, token))
        {
            return Err(gap(input, "MOS extra/thermal terminal syntax"));
        }
    }
    let model = declared_model(input)?;
    Ok((vec![drain, gate, source, bulk], model))
}

fn parameters(input: &mut Input<'_>, designator: char) -> Result<Vec<ParameterAssignment>> {
    let leading = if designator == 'q' {
        opt(leading_value).parse_next(input)?
    } else {
        None
    };
    let mut parameters: Vec<ParameterAssignment> = repeat(
        0..,
        alt((
            super::flags::instance,
            super::ic::vector,
            |input: &mut Input<'_>| scalar_assignment(input, designator),
            invalid_parameter,
        )),
    )
    .parse_next(input)?;
    if let Some(area) = leading {
        // INP2Q, like INP2D, applies the leading area after INPdevParse.
        parameters.push(assignment("area", area));
    }
    Ok(parameters)
}

fn scalar_assignment(input: &mut Input<'_>, designator: char) -> Result<ParameterAssignment> {
    let token = any
        .verify(move |token: &Token| {
            let key = token.text.to_ascii_lowercase();
            match designator {
                'q' => matches!(
                    key.as_str(),
                    "area" | "areab" | "areac" | "m" | "icvbe" | "icvce" | "temp" | "dtemp"
                ),
                _ => matches!(
                    key.as_str(),
                    "m" | "l"
                        | "w"
                        | "ad"
                        | "as"
                        | "pd"
                        | "ps"
                        | "nrd"
                        | "nrs"
                        | "nrg"
                        | "nrb"
                        | "n"
                        | "np"
                        | "ns"
                        | "vds"
                        | "vgs"
                        | "vbs"
                        | "icvds"
                        | "icvgs"
                        | "icvbs"
                        | "temp"
                        | "dtemp"
                        // bsim3/b3.c input-only syntax, not backend availability.
                        | "nqsmod"
                        | "acnqsmod"
                        | "geo"
                        | "delvto"
                        | "mulu0"
                        // bsim4/b4.c input-only syntax, likewise.
                        | "delvt0"
                        | "geomod"
                        | "min"
                        | "nf"
                        | "ngcon"
                        | "rbdb"
                        | "rbsb"
                        | "rbpb"
                        | "rbps"
                        | "rbpd"
                        | "rbodymod"
                        | "rgatemod"
                        | "rgeomod"
                        | "sa"
                        | "sb"
                        | "sc"
                        | "sd"
                        | "sca"
                        | "scb"
                        | "scc"
                        | "trnqsmod"
                        | "wnflag"
                        | "xgw"
                        | "mult_fn"
                        | "mult_i"
                        | "mult_q"
                ),
            }
        })
        .parse_next(input)?;
    let (_, value) = cut_err((opt(equals), value)).parse_next(input)?;
    Ok(named(
        &token.text.to_ascii_lowercase(),
        token.location.clone(),
        value,
    ))
}

fn invalid_parameter(input: &mut Input<'_>) -> Result<ParameterAssignment> {
    let token = peek(any).parse_next(input)?;
    if input.state.card.designator() == Some('m')
        && (token.number().is_some() || super::expression::is_expression_token(token))
    {
        return Err(malformed(
            input,
            "no unlabeled parameter permitted on MOSFET",
        ));
    }
    if matches!(
        token.kind,
        TokenKind::Equals | TokenKind::LParen | TokenKind::RParen | TokenKind::Comma
    ) {
        return Err(malformed(
            input,
            "expected a named scalar transistor parameter",
        ));
    }
    Err(gap(
        input,
        "unsupported transistor flags or additional/non-scalar parameters",
    ))
}

#[cfg(test)]
mod candidate_tests {
    use super::*;
    use crate::netlist::source::parse_deck_text;
    use std::path::Path;

    #[test]
    fn candidate_boundaries_do_not_depend_on_model_visibility() {
        let deck = parse_deck_text(
            Path::new("candidate.cir"),
            "Test\nM1 D G S FIRST SECOND W=1u L=2u\n",
        );
        let card = crate::netlist::card::RawCard::parse(&deck.lines[0]).unwrap();
        let first = Candidate::at(card.arguments(), 3).unwrap();
        let second = Candidate::at(card.arguments(), 4).unwrap();
        assert_eq!(first.model.text.to_ascii_lowercase(), "first");
        assert_eq!(second.model.text.to_ascii_lowercase(), "second");
        assert_eq!(first.setters[0].text.to_ascii_lowercase(), "second");
        assert_eq!(second.setters[0].text.to_ascii_lowercase(), "w");
        assert_eq!(second.terminals.len(), 4);
        assert!(Candidate::at(card.arguments(), 7).is_none());
    }
}

//! Positioned variable-port Q/M syntax from `inp2q.c` and `inp2m.c`.
//! Source card interpretation and the expanded physical model scan are
//! distinct. Every possible connection/model boundary retains its ordered
//! setter tail, including an error that matters only if that boundary wins.

use winnow::Parser as _;
use winnow::combinator::{alt, cut_err, opt, peek, repeat};
use winnow::token::any;

use crate::netlist::ast::{DeviceInstance, ParameterAssignment};
use crate::netlist::card::RawCard;
use crate::netlist::token::{Token, TokenKind};
use crate::primitives::{SpiceError, SpiceResult};
use winnow::stream::TokenSlice;

use super::grammar::{Context, Failure, Input, ParsedCard, Result, gap};
use super::scopes::ModelVisibility;
use super::syntax::{
    assignment, canonical_node, equals, leading_value, malformed, named, named_device, value,
};

/// A borrowed candidate split; the raw card owns every positioned token.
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

    fn input(self, card: &'a RawCard, auto_gnd: bool) -> Input<'a> {
        Input {
            input: TokenSlice::new(self.setters),
            state: Context {
                card,
                auto_gnd,
                declared_models: ModelVisibility::default(),
            },
        }
    }

    fn parse_setters(
        self,
        card: &'a RawCard,
        auto_gnd: bool,
        designator: char,
    ) -> SpiceResult<Vec<ParameterAssignment>> {
        (|input: &mut Input<'a>| parameters(input, designator))
            .parse(self.input(card, auto_gnd))
            .map_err(|error| error.into_inner().0)
    }

    fn validate_model(self, designator: char) -> SpiceResult<()> {
        if designator == 'q'
            && !self
                .model
                .text
                .bytes()
                .any(|byte| byte.is_ascii_alphabetic())
        {
            return Err(SpiceError::parse(
                self.model.location.clone(),
                "BJT model name must contain an ASCII alphabetic character",
            ));
        }
        if self
            .model
            .number()
            .is_some_and(|number| !number.is_finite())
        {
            return Err(SpiceError::parse(
                self.model.location.clone(),
                "non-finite transistor numeric literal",
            ));
        }
        if self.model.number().is_some() {
            let reference = if designator == 'q' {
                "src/spicelib/parser/inp2q.c"
            } else {
                "src/spicelib/parser/inp2m.c"
            };
            return Err(SpiceError::not_yet_ported(
                format!(
                    "{}: numeric-looking transistor model names",
                    self.model.location
                ),
                reference,
            ));
        }
        Ok(())
    }

    fn source_instance(
        self,
        card: &'a RawCard,
        name: String,
        designator: char,
        auto_gnd: bool,
    ) -> SpiceResult<DeviceInstance> {
        self.validate_model(designator)?;
        let parameters = self.parse_setters(card, auto_gnd, designator)?;
        Ok(DeviceInstance {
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
        })
    }
}

/// All possible boundaries for the C variable-port scan, in terminal order.
fn boundaries(card: &RawCard, designator: char) -> impl Iterator<Item = Candidate<'_>> {
    let maximum = if designator == 'q' { 5 } else { 7 };
    (3..=maximum).map_while(|ports| Candidate::at(card.arguments(), ports))
}

/// A possible boundary and its independently parsed setter tail. Geometry
/// must be available even when a preceding word is not a valid setter.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct TransistorBoundary {
    pub(crate) ports: usize,
    pub(crate) parameters: SpiceResult<Vec<ParameterAssignment>>,
    pub(crate) geometry: SpiceResult<Vec<ParameterAssignment>>,
}

fn geometry_parameters(input: &mut Input<'_>) -> Result<Vec<ParameterAssignment>> {
    let mut geometry = Vec::new();
    while let Some(token) = input.input.first() {
        if ["l", "w", "nf", "wnflag"]
            .iter()
            .any(|keyword| token.is_keyword(keyword))
        {
            geometry.push(scalar_assignment(input, 'm')?);
        } else {
            any.parse_next(input)?;
        }
    }
    Ok(geometry)
}

pub(crate) fn transistor_boundaries(
    card: &RawCard,
    designator: char,
    auto_gnd: bool,
) -> Vec<TransistorBoundary> {
    boundaries(card, designator)
        .map(|candidate| TransistorBoundary {
            ports: candidate.terminals.len(),
            parameters: candidate
                .validate_model(designator)
                .and_then(|()| candidate.parse_setters(card, auto_gnd, designator)),
            geometry: if designator == 'm' {
                geometry_parameters
                    .parse(candidate.input(card, auto_gnd))
                    .map_err(|error| error.into_inner().0)
            } else {
                Ok(Vec::new())
            },
        })
        .collect()
}

/// Choose a *source syntax* projection for the typed setters and value sites.
/// This does not select a physical model. If the source counter designates
/// a non-model word (for example a BJT exponent-spelled area), the first
/// syntactically valid boundary supplies that projection instead.
fn source_instance(
    card: &RawCard,
    name: &str,
    designator: char,
    auto_gnd: bool,
) -> SpiceResult<DeviceInstance> {
    let source_ports = card.transistor_source_ports();
    let mut first_valid = None;
    let mut first_error = None;
    for candidate in boundaries(card, designator) {
        let result = candidate.source_instance(card, name.to_owned(), designator, auto_gnd);
        if Some(candidate.terminals.len()) == source_ports {
            if result.is_ok() {
                return result;
            }
            first_error = result.err();
        } else {
            match result {
                Ok(instance) => {
                    first_valid.get_or_insert(instance);
                }
                Err(error) => {
                    first_error.get_or_insert(error);
                }
            }
        }
    }
    first_valid.ok_or_else(|| {
        first_error.unwrap_or_else(|| {
            SpiceError::parse(
                card.location.clone(),
                "expected at least three terminals and a transistor model",
            )
        })
    })
}

pub(super) fn transistor_card<'a>(input: &mut Input<'a>) -> Result<ParsedCard> {
    let (instance, designator) = named_device("qm").parse_next(input)?;
    cut_err(|input: &mut Input<'a>| {
        let result = source_instance(
            input.state.card,
            &instance.text.to_ascii_lowercase(),
            designator,
            input.state.auto_gnd,
        )
        .map_err(|error| winnow::error::ErrMode::Cut(Failure(error)))?;
        input.input = TokenSlice::new(&[]);
        Ok(ParsedCard::Device(result))
    })
    .parse_next(input)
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

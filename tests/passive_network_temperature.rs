//! Contextual storage uses the same physical recipe for all load paths.
use std::path::Path;

use ngspice_rs::{
    analysis::{Plot, RunConfig},
    netlist::{Parser, source::parse_deck_text, writer::write_netlist},
    primitives::{Complex, SpiceError, SpiceResult},
};

fn solve(body: &str) -> SpiceResult<Plot> {
    let source = format!(
        "Storage temperature\n.options reltol=1e-9 abstol=1e-12 vntol=1e-10\n{body}\n.end\n"
    );
    let deck = parse_deck_text(Path::new("storage-temperature.cir"), &source);
    let parsed = Parser::new().parse_deck(&deck)?;
    // The writer must preserve the occurrence expressions and complete
    // last-set vectors, including the explicit empty vector.
    let written = write_netlist(&parsed)?;
    let reparsed = Parser::new().parse_deck(&parse_deck_text(
        Path::new("storage-roundtrip.cir"),
        &written,
    ))?;
    let config = RunConfig::from_netlist(&reparsed)?;
    let mut circuit = config.circuit(&reparsed)?;
    circuit.finalize()?;
    config
        .plans_for(&reparsed.analyses)?
        .first()
        .ok_or_else(|| SpiceError::circuit("missing analysis"))?
        .run(&mut circuit, &config.context())
}

fn at(plot: &Plot, name: &str) -> SpiceResult<Complex> {
    plot.value(name, 0)
        .ok_or_else(|| SpiceError::circuit(format!("missing {name}")))
}

fn close(got: Complex, want: Complex) {
    assert!(
        (got - want).magnitude() <= 2e-8 * want.magnitude() + 1e-10,
        "{got:?} != {want:?}"
    );
}

#[test]
fn explicit_storage_matches_temperature_polynomial_witnesses() -> SpiceResult<()> {
    for (card, options, real, imaginary) in [
        (
            "c1 p 0 2u pn_rseries=5 pn_storage_tc=.01",
            ".temp 27",
            0.4797550849386705,
            -0.2759984995014461,
        ),
        (
            "c1 p 0 2u pn_rseries=5 pn_storage_tc=.01",
            ".temp 127",
            0.3771577201505801,
            -0.1652140460077680,
        ),
        (
            "c1 p 0 2u pn_rseries=5 pn_storage_tc=.01 temp=27",
            ".temp 127\n.options tnom=50",
            0.5479296714032754,
            -0.3114685169755245,
        ),
        (
            "c1 p 0 2u pn_rseries=5 pn_storage_tc=.01 temp=127",
            ".temp 27\n.options tnom=50",
            0.3882872619512899,
            -0.1833467156548587,
        ),
        (
            "c1 p 0 2u pn_storage_tc=({a}, {a*a}, {a*a*a})",
            ".temp 127\n.param a=.01",
            0.03807176084762064,
            -0.1913695427009801,
        ),
        (
            "l1 p 0 3m pn_rseries=5 pn_storage_tc=.01 pn_storage_tnom=27",
            ".temp 27",
            0.9958048501119162,
            0.05271780827644847,
        ),
        (
            "l1 p 0 3m pn_rseries=5 pn_storage_tc=.01 pn_storage_tnom=27",
            ".temp 127\n.options tnom=50",
            0.9989462392581887,
            0.02648389604092536,
        ),
        (
            "l1 p 0 3m pn_rseries=1m pn_storage_tc=(.01 .0001) pn_storage_tnom=27",
            ".temp 127",
            0.9996873468177956,
            0.01767835309071601,
        ),
        (
            "l1 p 0 3m pn_rseries=1m pn_storage_tc=.01 pn_storage_tnom=50",
            ".temp 127",
            0.9991023550498043,
            0.02994577479745143,
        ),
    ] {
        let plot = solve(&format!(
            "v1 s 0 2 ac 1\nr1 s p 10\n{card}\n{options}\n.ac lin 1 10k 10k"
        ))?;
        close(at(&plot, "v(p)")?, Complex::new(real, imaginary));
    }
    Ok(())
}

#[test]
fn signed_zero_and_high_order_factors_keep_the_primary_storage() -> SpiceResult<()> {
    for (card, expected) in [
        ("2u pn_storage_tc=-.01", "0"),
        ("2u pn_storage_tc=-.02", "-2u"),
        ("-2u pn_storage_tc=-.02", "2u"),
        ("2u pn_storage_tc=(0 0 0 0 0 0 0 1e-16)", "4u"),
        (
            "2u pn_storage_tc=(.01 .0001 .000001) pn_storage_tc=.02",
            "6u",
        ),
        ("2u pn_storage_tc=(.01 .0001) pn_storage_tc=()", "2u"),
        ("2u m=-2 pn_storage_tc=.01", "-8u"),
    ] {
        let deck = |value: &str| {
            format!(
                "v1 s 0 ac 1\nr1 s p 10\nc1 p 0 {value} pn_rseries=0\n.temp 127\n.ac lin 1 10k 10k"
            )
        };
        close(
            at(&solve(&deck(card))?, "v(p)")?,
            at(&solve(&deck(expected))?, "v(p)")?,
        );
    }
    Ok(())
}

#[test]
fn nominal_mutual_basis_is_independent_of_contextual_self_storage() -> SpiceResult<()> {
    let circuit = |policy: &str| {
        format!(
            "v1 s 0 ac 1\nr1 s p 10\nl1 p 0 3m pn_storage_tc=.01 pn_storage_tnom=27 {policy}\nl2 q 0 12m pn_storage_tc=.01 pn_storage_tnom=27 temp=27 {policy}\nk1 l1 l2 .5\nr2 q 0 100\n.temp 127\n.ac lin 1 100 100"
        )
    };
    let nominal = solve(&circuit("pn_coupling_nominal=1"))?;
    close(
        at(&nominal, "v(p)")?,
        Complex::new(0.1266031236217671, 0.3278718475070304),
    );
    close(
        at(&nominal, "v(q)")?,
        Complex::new(0.07379578375932881, 0.1590673616189068),
    );
    let contextual = solve(&circuit("pn_coupling_nominal=0"))?;
    close(
        at(&contextual, "v(q)")?,
        Complex::new(0.1037397687879336, 0.2244266146480546),
    );
    Ok(())
}

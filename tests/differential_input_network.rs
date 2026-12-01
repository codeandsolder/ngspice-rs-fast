//! Native input-network qualification against independent terminal admittance
//! equations, including supply excitation and isolation by cascaded buffers.
use std::{f64::consts::TAU, path::Path};
#[path = "differential_input_network/spectral.rs"]
mod spectral;
#[path = "differential_input_network/transient.rs"]
mod transient;
#[path = "differential_input_network/voltage_noise.rs"]
mod voltage_noise;

use ngspice_rs::{
    analysis::{AnalysisContext, AnalysisInput, Plot},
    devices::{
        Circuit, ControlledKind, ControlledSource, ElaborationLimits,
        code_model::{
            input_network::{
                DifferentialInputSpec, InputBufferPole, InputCandidates, PreparedDifferentialInput,
            },
            rational::LoadedVoltageSpec,
        },
    },
    netlist::{Parser, source::parse_deck_text},
    primitives::{AnalysisKind, Complex, NodeId, SpiceResult},
};

const ONE: Complex = Complex::real(1.);
const PHASE_SCALE: f64 = 1e6;
const POLE_CAP: f64 = 3e-6;
const RAIL_CAP: f64 = 1e-7;
const DIFF_CAP: f64 = 3e-7;

fn phase() -> LoadedVoltageSpec<'static> {
    LoadedVoltageSpec {
        transfer_numerator: &[1., 1.],
        impedance_numerator: &[12.5, 6., 1.],
        denominator: &[31.25, 17.5, 6., 1.],
        frequency_scale: PHASE_SCALE,
        initial: None,
    }
}

fn spec(phase_filter: bool, buffer: bool) -> DifferentialInputSpec<'static> {
    DifferentialInputSpec {
        compensation: phase_filter.then(phase),
        buffer: buffer.then_some(InputBufferPole {
            resistance: 1.,
            capacitance: POLE_CAP,
        }),
        rail_capacitance: [[RAIL_CAP; 2]; 2],
        differential_capacitance: DIFF_CAP,
        damping_scale: 1.,
    }
}

fn circuit(body: &str, material: &PreparedDifferentialInput) -> SpiceResult<Circuit> {
    let deck = Parser::new().parse_deck(&parse_deck_text(
        Path::new("input-network.cir"),
        &format!("input network\n{body}\n.end\n"),
    ))?;
    let mut c = Circuit::from_netlist(&deck)?;
    let inputs = ["plus", "minus"].map(|name| c.nodes().get(name).unwrap());
    let rails = ["dd", "ss"].map(|name| c.nodes().get(name).unwrap());
    let sense = material
        .bind(&mut c, "network", InputCandidates::primary(inputs), rails)?
        .primary;
    for (name, terminal) in ["senseplus", "senseminus"].into_iter().zip(sense) {
        let out = c.add_node(name)?;
        c.add_device(Box::new(ControlledSource::voltage_controlled(
            format!("e{name}"),
            ControlledKind::Vcvs,
            [out, NodeId::GROUND],
            [terminal, rails[1]],
            1.,
        )?))?;
    }
    c.finalize()?;
    Ok(c)
}

fn run(
    c: &mut Circuit,
    kind: AnalysisKind,
    arguments: &[&str],
    context: &AnalysisContext,
) -> SpiceResult<Plot> {
    let mut input =
        AnalysisInput::with_arguments(kind, arguments.iter().copied().filter(|&arg| arg != "uic"));
    input.uic = arguments.contains(&"uic");
    input.resolve()?.run(c, context)
}

fn close(got: Complex, want: Complex) {
    let error = (got - want).magnitude();
    assert!(
        error <= 2e-9_f64.mul_add(want.magnitude(), 1e-11),
        "{got:?} != {want:?}; error {error:e}"
    );
}

fn at(plot: &Plot, name: &str, index: usize) -> Complex {
    plot.value(name, index)
        .unwrap_or_else(|| panic!("missing {name}"))
}

fn phase_responses(s: Complex) -> (Complex, Complex) {
    let x = s / Complex::real(PHASE_SCALE);
    let denominator =
        ((Complex::real(31.25) * x + Complex::real(17.5)) * x + Complex::real(6.)) * x + ONE;
    (
        (ONE + x) / denominator,
        ((Complex::real(12.5) * x + Complex::real(6.)) * x + ONE) / denominator,
    )
}

// Sum/difference diagonalization of the symmetric physical capacitance
// matrix, independently of the companion equations and internal topology.
fn expected(
    voltages: [Complex; 4],
    frequency: Complex,
    gmin: f64,
    phase_filter: bool,
    buffer: bool,
) -> ([Complex; 2], [Complex; 4]) {
    let [vp, vn, dd, ss] = voltages;
    let [vp, vn, dd] = [vp - ss, vn - ss, dd - ss];
    let (transfer, mut impedance) = if phase_filter {
        phase_responses(frequency)
    } else {
        (ONE, Complex::ZERO)
    };
    let pole = if buffer {
        // Independent buffer unloads the preceding phase stage.
        impedance = ONE;
        frequency * Complex::real(POLE_CAP)
    } else {
        Complex::ZERO
    };
    let charge_admittance = frequency + Complex::real(gmin);
    let rail = charge_admittance * Complex::real(RAIL_CAP);
    let diff = charge_admittance * Complex::real(DIFF_CAP);
    let difference =
        transfer * (vp - vn) / (ONE + impedance * (pole + Complex::real(2.) * (rail + diff)));
    let sum = (transfer * (vp + vn) + Complex::real(2.) * impedance * rail * dd)
        / (ONE + impedance * (pole + Complex::real(2.) * rail));
    let sense = [
        Complex::real(0.5) * (sum + difference),
        Complex::real(0.5) * (sum - difference),
    ];
    let upper = rail * (Complex::real(2.) * dd - sum);
    let currents = if phase_filter || buffer {
        // Isolated input drive, all input-network current returns via rails.
        [Complex::ZERO, Complex::ZERO, upper, -upper]
    } else {
        [
            rail * (Complex::real(2.) * vp - dd) + diff * difference,
            rail * (Complex::real(2.) * vn - dd) - diff * difference,
            upper,
            -rail * sum,
        ]
    };
    (sense, currents)
}

fn check_response(plot: &Plot, index: usize, sense: [Complex; 2], currents: [Complex; 4]) {
    for (name, expected) in ["v(senseplus)", "v(senseminus)"].into_iter().zip(sense) {
        close(at(plot, name, index), expected);
    }
    for (name, current) in ["i(vplus)", "i(vminus)", "i(vdd)", "i(vss)"]
        .into_iter()
        .zip(currents)
    {
        close(at(plot, name, index), -current);
    }
}

#[test]
fn all_input_topologies_match_complete_terminal_matrix() -> SpiceResult<()> {
    for phase_filter in [false, true] {
        for buffer in [false, true] {
            let material = PreparedDifferentialInput::prepare(spec(phase_filter, buffer))?;
            for basis in 0..4 {
                let dc = [1.2, -0.5, 3.3, -1.7];
                let ac = std::array::from_fn::<_, 4, _>(|index| f64::from(index == basis));
                let body = format!(
                    "vplus plus 0 dc {} ac {}\nvminus minus 0 dc {} ac {}\n\
                     vdd dd 0 dc {} ac {}\nvss ss 0 dc {} ac {}",
                    dc[0], ac[0], dc[1], ac[1], dc[2], ac[2], dc[3], ac[3],
                );
                let mut c = circuit(&body, &material)?;
                for gmin in [0., 1e-12, 1000.] {
                    let context = AnalysisContext {
                        gmin,
                        ..Default::default()
                    };
                    let op = run(&mut c, AnalysisKind::OperatingPoint, &[], &context)?;
                    let (sense, currents) = expected(
                        dc.map(Complex::real),
                        Complex::ZERO,
                        gmin,
                        phase_filter,
                        buffer,
                    );
                    check_response(&op, 0, sense, currents);
                    let ac_plot = run(
                        &mut c,
                        AnalysisKind::Ac,
                        &["dec", "4", "100", "100meg"],
                        &context,
                    )?;
                    for index in 0..ac_plot.point_count() {
                        let s = Complex::imaginary(TAU * at(&ac_plot, "frequency", index).re);
                        let (sense, currents) =
                            expected(ac.map(Complex::real), s, gmin, phase_filter, buffer);
                        check_response(&ac_plot, index, sense, currents);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn physical_capacitance_matrix_supports_independent_rail_values() -> SpiceResult<()> {
    // Independent asymmetric physical ports; solve the exact 2x2 nodal
    // admittance system rather than assuming common/differential separation.
    let mut input = spec(true, true);
    input.rail_capacitance = [[2e-8, 3e-8], [5e-8, 7e-8]];
    input.differential_capacitance = 11e-8;
    input.damping_scale = 3.;
    let material = PreparedDifferentialInput::prepare(input)?;
    let mut circuit_instance = circuit(
        "vplus plus 0 dc 1 ac 1\nvminus minus 0 dc -1 ac 2\n\
         vdd dd 0 dc 3 ac 3\nvss ss 0 dc -2 ac 4",
        &material,
    )?;
    let context = AnalysisContext {
        gmin: 1e4,
        ..Default::default()
    };
    let plot = run(
        &mut circuit_instance,
        AnalysisKind::Ac,
        &["dec", "8", "1", "100meg"],
        &context,
    )?;
    for index in 0..plot.point_count() {
        let frequency = Complex::imaginary(TAU * at(&plot, "frequency", index).re);
        let charge_admittance = frequency + Complex::real(input.damping_scale * context.gmin);
        let [[pt, pb], [nt, nb]] = input
            .rail_capacitance
            .map(|row| row.map(|cap| Complex::real(cap) * charge_admittance));
        let diff = Complex::real(input.differential_capacitance) * charge_admittance;
        let pole = frequency * Complex::real(POLE_CAP);
        let plus_diagonal = ONE + pole + pt + pb + diff;
        let minus_diagonal = ONE + pole + nt + nb + diff;
        let transfer = phase_responses(frequency).0;
        // Inputs relative to VSS are -3/-2, supply span is -1.
        let plus_rhs = Complex::real(-3.) * transfer - pt;
        let minus_rhs = Complex::real(-2.) * transfer - nt;
        let off_diagonal_product = diff * diff;
        let determinant = plus_diagonal * minus_diagonal - off_diagonal_product;
        let vp = (minus_diagonal * plus_rhs + diff * minus_rhs) / determinant;
        let vn = (plus_diagonal * minus_rhs + diff * plus_rhs) / determinant;
        let upper = -pt * (ONE + vp) - nt * (ONE + vn);
        check_response(
            &plot,
            index,
            [vp, vn],
            [Complex::ZERO, Complex::ZERO, upper, -upper],
        );
    }
    Ok(())
}

#[test]
fn buffered_differential_ramp_uses_physical_charge_and_configured_damping() -> SpiceResult<()> {
    let material = PreparedDifferentialInput::prepare(spec(false, true))?;
    let mut c = circuit(
        "vplus plus 0 pwl(0 0 1u 0.5 50u 0.5)\n\
         vminus minus 0 pwl(0 0 1u -0.5 50u -0.5)\nvdd dd 0 0\nvss ss 0 0",
        &material,
    )?;
    let context = AnalysisContext {
        gmin: 1e4,
        ..Default::default()
    };
    let physical = 2. * (RAIL_CAP + DIFF_CAP);
    let decay = context.gmin.mul_add(physical, 1.);
    let tau = (POLE_CAP + physical) / decay;
    let ramp = 1e-6;
    let integral = |t: f64| {
        if t <= 0. {
            0.
        } else {
            tau.mul_add((-t / tau).exp_m1(), t) / decay
        }
    };
    for method in ["method=trap", "method=gear"] {
        let plot = run(
            &mut c,
            AnalysisKind::Transient,
            &["10n", "50u", "0", "10n", method],
            &context,
        )?;
        assert!(plot.point_count() > 1000);
        for index in 0..plot.point_count() {
            let t = at(&plot, "time", index).re;
            let differential = (integral(t) - integral(t - ramp)) / ramp;
            for (name, sign) in [("v(senseplus)", 0.5), ("v(senseminus)", -0.5)] {
                let actual = at(&plot, name, index).re;
                assert!(
                    f64::mul_add(sign, -differential, actual).abs() <= 2e-5,
                    "{method}: t={t:e} {actual:e}"
                );
            }
            for name in ["i(vplus)", "i(vminus)", "i(vdd)", "i(vss)"] {
                close(at(&plot, name, index), Complex::ZERO);
            }
        }
    }
    Ok(())
}

#[test]
fn generated_input_network_is_noiseless_and_transactional() -> SpiceResult<()> {
    for phase_filter in [false, true] {
        for buffer in [false, true] {
            let material = PreparedDifferentialInput::prepare(spec(phase_filter, buffer))?;
            let mut c = circuit(
                "vplus plus 0 dc 1 ac 1\nvminus minus 0 0\nvdd dd 0 3\nvss ss 0 -2",
                &material,
            )?;
            let plot = run(
                &mut c,
                AnalysisKind::Noise,
                &["v(senseplus)", "vplus", "lin", "2", "100", "200"],
                &AnalysisContext::default(),
            )?;
            for index in 0..plot.point_count() {
                close(at(&plot, "onoise_spectrum", index), Complex::ZERO);
                close(at(&plot, "inoise_spectrum", index), Complex::ZERO);
            }
        }
    }
    let material = PreparedDifferentialInput::prepare(spec(true, true))?;
    let mut c = Circuit::with_elaboration_limits(ElaborationLimits {
        devices: 3,
        ..Default::default()
    });
    let plus = c.add_node("plus")?;
    let minus = c.add_node("minus")?;
    let before = c.nodes().len();
    assert!(
        material
            .bind(
                &mut c,
                "network",
                InputCandidates::primary([plus, minus]),
                [NodeId::GROUND; 2]
            )
            .is_err()
    );
    assert_eq!(c.nodes().len(), before);
    assert!(c.devices().is_empty());

    let mut c = Circuit::new();
    let plus = c.add_node("plus")?;
    let minus = c.add_node("minus")?;
    c.add_node("network#buffer1")?;
    let before = c.nodes().len();
    assert!(
        material
            .bind(
                &mut c,
                "network",
                InputCandidates::primary([plus, minus]),
                [NodeId::GROUND; 2]
            )
            .is_err()
    );
    assert_eq!(c.nodes().len(), before);
    assert!(c.devices().is_empty());

    let empty = PreparedDifferentialInput::prepare(DifferentialInputSpec {
        compensation: None,
        buffer: None,
        rail_capacitance: [[0.; 2]; 2],
        differential_capacitance: 0.,
        damping_scale: 1.,
    })?;
    assert_eq!(
        empty.bind(
            &mut c,
            "empty",
            InputCandidates::primary([plus, minus]),
            [NodeId::GROUND; 2]
        )?,
        InputCandidates::primary([plus, minus])
    );
    assert_eq!(c.nodes().len(), before);
    assert!(c.devices().is_empty());
    Ok(())
}

// These are actual forced-terminal AC observations, not the analytic
// input-network equations above. Re-embed the solved sense voltage using
// the independently characterized, linear short-circuit output stage.
#[derive(Clone, Copy)]
struct MeasuredCase<'a> {
    archive: &'a str,
    basis: &'a str,
    rail: f64,
    differential: f64,
    ft: f64,
    phase_scale: f64,
    gm: f64,
}

impl<'a> MeasuredCase<'a> {
    fn parse(columns: &[&'a str; 19]) -> Self {
        Self {
            archive: columns[0],
            basis: columns[2],
            rail: columns[3].parse().unwrap(),
            differential: columns[4].parse().unwrap(),
            ft: columns[5].parse().unwrap(),
            phase_scale: columns[6].parse().unwrap(),
            gm: columns[7].parse().unwrap(),
        }
    }

    fn material(self) -> SpiceResult<PreparedDifferentialInput> {
        PreparedDifferentialInput::prepare(DifferentialInputSpec {
            compensation: (self.phase_scale > 0.).then(|| LoadedVoltageSpec {
                frequency_scale: self.phase_scale,
                ..phase()
            }),
            buffer: (self.ft > 0.).then_some(InputBufferPole {
                resistance: 1.,
                capacitance: self.ft,
            }),
            rail_capacitance: [[self.rail; 2]; 2],
            differential_capacitance: self.differential,
            damping_scale: 1.,
        })
    }

    fn excitation(self, port: &str) -> f64 {
        f64::from(self.basis == port)
    }

    fn circuit(self) -> SpiceResult<Circuit> {
        let body = format!(
            "vplus plus 0 dc 2.5 ac {}\nvminus minus 0 dc 2.5 ac {}\n\
             vdd dd 0 dc 5 ac {}\nvss ss 0 dc 0 ac {}",
            self.excitation("non"),
            self.excitation("inv"),
            self.excitation("dd"),
            self.excitation("ss"),
        );
        circuit(&body, &self.material()?)
    }

    // Only the test measurement is de-embedded; no complementary output
    // implementation is introduced here. Supply/output common-mode
    // RROPAMP excitations are not used in this fixture.
    fn reembed(self, f: f64, differential: Complex, mut currents: [Complex; 5]) -> [Complex; 5] {
        let [_, _, upper, lower, measured_output] = &mut currents;
        if self.archive == "multgm-ft" {
            let active = Complex::real(self.gm) * differential;
            let out = self.excitation("out");
            *upper = *upper - Complex::real(1e-11 * (self.excitation("dd") - out));
            *lower = *lower - Complex::real(1e-11 * (self.excitation("ss") - out));
            if self.gm > 0. {
                *upper = *upper - active;
            } else {
                *lower = *lower - active;
            }
            *measured_output = active
                + Complex::real(
                    1e-11 * ((-2_f64).mul_add(out, self.excitation("dd") + self.excitation("ss"))),
                );
        } else {
            // Fixed independently characterized RROPAMP experiment:
            // GBW=100 kHz, AVOL=1000, RLOAD=1k, ROUT=10k, ZX=100, Cm=1p.
            let gm2 = 0.0089;
            let cm = 1e-12;
            let gm1 = TAU * 1e5 * cm / (100. * gm2);
            let g1 = gm1 * gm2 / (1000. * 0.0011) + 2e-11;
            let sc = Complex::imaginary(TAU * f * cm);
            let active = Complex::real(gm1) * (Complex::real(gm2) - sc) / (Complex::real(g1) + sc)
                * differential;
            // Each rail supplies half the linearized active current at
            // this forced zero differential operating point.
            *upper = *upper - active * Complex::real(0.5);
            *lower = *lower - active * Complex::real(0.5);
            *measured_output = active;
        }
        currents
    }
}

#[test]
fn measured_physical_input_ac_networks() -> SpiceResult<()> {
    let rows: Vec<[&str; 19]> = include_str!("fixtures/native-amplifier-input/input-ac.csv")
        .lines()
        .skip(1)
        .map(|line| line.split(',').collect::<Vec<_>>().try_into().unwrap())
        .collect();
    let context = AnalysisContext {
        gmin: 1e-8,
        ..Default::default()
    };
    let mut cases = 0;
    for group in rows.chunk_by(|a, b| a[..8] == b[..8]) {
        let case = MeasuredCase::parse(&group[0]);
        let mut c = case.circuit()?;
        cases += 1;
        for row in group {
            let plot = run(
                &mut c,
                AnalysisKind::Ac,
                &["lin", "1", row[8], row[8]],
                &context,
            )?;
            assert_eq!(plot.point_count(), 1);
            let f = at(&plot, "frequency", 0).re;
            let differential = at(&plot, "v(senseplus)", 0) - at(&plot, "v(senseminus)", 0);
            let mut currents = [Complex::ZERO; 5];
            for (current, name) in
                currents
                    .iter_mut()
                    .zip(["i(vplus)", "i(vminus)", "i(vdd)", "i(vss)"])
            {
                *current = at(&plot, name, 0);
            }
            let predicted = case.reembed(f, differential, currents);
            for (index, predicted) in predicted.into_iter().enumerate() {
                let measured = Complex::new(
                    row[9 + 2 * index].parse().unwrap(),
                    row[10 + 2 * index].parse().unwrap(),
                );
                let error = (predicted - measured).magnitude();
                assert!(
                    error <= 5e-8_f64.mul_add(measured.magnitude(), 5e-12),
                    "{} case {} {} f={f:e} terminal {index}: {predicted:?} != {measured:?}; error {error:e}",
                    row[0],
                    row[1],
                    row[2],
                );
            }
        }
    }
    assert_eq!(cases, 55);
    assert_eq!(rows.len(), 2970);
    Ok(())
}

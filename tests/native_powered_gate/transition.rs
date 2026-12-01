//! Reproduce all independently measured transition currents at their exact sample times.
use super::{close, deck, number, plan};
use ngspice_rs::analysis::{Plot, companion_transient};
use ngspice_rs::primitives::{AnalysisKind, SpiceResult};
use std::fmt::Write as _;

const TIME_TOLERANCE: f64 = 1e-12;

#[derive(Clone, Copy, Debug)]
struct Material {
    resistance: [f64; 2],
    multiplier: f64,
    duration: [f64; 2],
    delay: [f64; 2],
    supply: [f64; 2],
    output: f64,
}

impl Material {
    fn parse(row: &str) -> Self {
        let fields: Vec<_> = row.split('|').collect();
        let [
            _,
            _,
            source,
            sink,
            multiplier,
            _,
            rise,
            fall,
            rise_delay,
            fall_delay,
            upper,
            lower,
            output,
            _,
            _,
        ] = fields.as_slice()
        else {
            panic!("bad transition reference row");
        };
        let rise_delay = number(rise_delay);
        let fall_delay = number(fall_delay);
        Self {
            resistance: [number(source), number(sink)],
            multiplier: number(multiplier),
            duration: [number(rise), number(fall)],
            delay: [
                rise_delay,
                if fall_delay > 0. {
                    fall_delay
                } else {
                    rise_delay
                },
            ],
            supply: [number(upper), number(lower)],
            output: number(output),
        }
    }

    fn deck(self, rows: &[&str]) -> String {
        let [upper, lower] = self.supply;
        let [source, sink] = self.resistance;
        let [rise, fall] = self.duration;
        let [rise_delay, fall_delay] = self.delay;
        let mut marker = String::from("vmarker marker 0 PWL(0 0");
        for row in rows {
            let time = row.split('|').nth(1).unwrap();
            // The marker is electrically isolated and identically zero. Its
            // knots only make the transient driver visit the oracle times.
            write!(marker, " {time} 0").unwrap();
        }
        marker.push(')');
        format!(
            "rail transition replay\nvdd dd 0 {upper}\nvss ss 0 {lower}\nvq q 0 {}\nvin in 0 PWL(0 {lower} 1u {lower} 1.01u {upper} 5u {upper} 5.01u {lower} 10u {lower})\n{marker}\na1 %vd(dd ss) %v[q null] %v[in] model\n.model model rail_powered_gate(source_resistance={source} sink_resistance={sink} impedance_multiplier={} rise_time={rise} fall_time={fall} rise_delay={rise_delay} fall_delay={fall_delay} timetol={TIME_TOLERANCE})\n.options reltol=1e-7 abstol=1e-11 vntol=1e-9\n.end\n",
            self.output, self.multiplier
        )
    }

    fn conductances(self, currents: [f64; 2]) -> [f64; 2] {
        [
            -currents[0] / (self.supply[0] - self.output),
            currents[1] / (self.output - self.supply[1]),
        ]
    }

    fn phase_tolerance(self) -> f64 {
        TIME_TOLERANCE / self.duration[0].min(self.duration[1])
    }

    // Bound the change in either measured conductance over the independent
    // oracle's phase uncertainty. The local interval avoids a large global
    // derivative bound for high/low transition impedance multipliers.
    fn conductance_uncertainty(self, phase: f64) -> f64 {
        let tolerance = self.phase_tolerance();
        let lo = (phase - tolerance).max(0.);
        let hi = (phase + tolerance).min(1.);
        let [source, sink] = self.resistance;
        let resistance = |p: f64| (source - sink).mul_add(p, sink);
        let factor = |p: f64| (4. * (self.multiplier - 1.)).mul_add(p * (1. - p), 1.);
        let resistance_min = resistance(lo).min(resistance(hi));
        let resistance_max = resistance(lo).max(resistance(hi));
        let center = 0.5_f64.clamp(lo, hi);
        let factor_min = factor(lo).min(factor(hi)).min(factor(center));
        let factor_max = factor(lo).max(factor(hi)).max(factor(center));
        let denominator_min = resistance_min * factor_min;
        let slope = (source - sink).abs().mul_add(
            factor_max,
            4. * (self.multiplier - 1.).abs()
                * resistance_max
                * 2.0_f64
                    .mul_add(lo, -1.)
                    .abs()
                    .max(2.0_f64.mul_add(hi, -1.).abs()),
        );
        tolerance * (denominator_min.recip() + slope / denominator_min.powi(2))
    }

    fn compare(self, row: &str, actual: [f64; 2], expected: [f64; 2]) {
        let phase = |currents| {
            let [upper, lower] = self.conductances(currents);
            upper / (upper + lower)
        };
        let expected_phase = phase(expected);
        close(
            row,
            phase(actual),
            expected_phase,
            0.,
            self.phase_tolerance(),
        );
        let uncertainty = self.conductance_uncertainty(expected_phase);
        for ((got, want), rail) in actual.into_iter().zip(expected).zip(self.supply) {
            close(
                row,
                got,
                want,
                2e-10,
                uncertainty.mul_add((rail - self.output).abs(), 1e-14),
            );
        }
    }
}

fn current_at(plot: &Plot, times: &[f64], time: f64) -> [f64; 2] {
    let right = times.partition_point(|&t| t < time);
    let index =
        if right == 0 || (right < times.len() && times[right] - time <= time - times[right - 1]) {
            right
        } else {
            right - 1
        };
    close(
        "accepted reference sample time",
        times[index],
        time,
        8. * f64::EPSILON,
        0.,
    );
    [
        plot.value("i(vdd)", index).unwrap().re,
        plot.value("i(vss)", index).unwrap().re,
    ]
}

#[test]
fn independent_transition_terminal_currents_at_every_reference_time() -> SpiceResult<()> {
    let rows: Vec<_> = include_str!("../fixtures/native-powered-gate/gate_transition.psv")
        .lines()
        .skip(1)
        .collect();
    assert_eq!(rows.len(), 2373);
    let case = |row: &str| row.split('|').next().unwrap().parse::<usize>().unwrap();
    let groups = rows.chunk_by(|left, right| case(left) == case(right));
    let mut cases = 0;
    for group in groups {
        let material = Material::parse(group[0]);
        let (mut circuit, config) = deck(&material.deck(group))?;
        let request = plan(
            &config,
            AnalysisKind::Transient,
            &["10n", "10u", "0", "10n"],
        )?;
        let (plot, _) = companion_transient(&mut circuit, &request, &config.context())?;
        let times: Vec<_> = (0..plot.point_count())
            .map(|i| plot.value("time", i).unwrap().re)
            .collect();
        for row in group {
            let fields: Vec<_> = row.split('|').collect();
            let time = number(fields[1]);
            let expected = [number(fields[13]), number(fields[14])];
            material.compare(row, current_at(&plot, &times, time), expected);
        }
        cases += 1;
    }
    assert_eq!(cases, 7);
    Ok(())
}

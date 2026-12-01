//! Independent explicit ODE of the loaded phase filter and FT cascade.
//!
//! Sum and difference coordinates diagonalize the physical input capacitance
//! matrix. This reference integrates the resulting differential equations
//! directly; it does not use the solver's MNA stamps or companion histories.

use super::{DIFF_CAP, PHASE_SCALE, POLE_CAP, RAIL_CAP, at, circuit, run, spec};
use ngspice_rs::{
    analysis::AnalysisContext,
    devices::code_model::input_network::PreparedDifferentialInput,
    primitives::{AnalysisKind, SpiceResult},
};
use std::f64::consts::TAU;

const GMIN: f64 = 1000.;
const A: [f64; 3] = [1. / 31.25, 6. / 31.25, 17.5 / 31.25];
const B: f64 = 1. / 31.25;
const Z: [f64; 3] = [1. / 31.25, 6. / 31.25, 12.5 / 31.25];
type State = [f64; 4];

#[derive(Clone, Copy)]
struct Harmonic {
    offset: f64,
    amplitude: f64,
    frequency: f64,
}

impl Harmonic {
    fn sample(self, time: f64) -> (f64, f64) {
        let omega = TAU * self.frequency;
        let (sin, cos) = (omega * time).sin_cos();
        (
            self.amplitude.mul_add(cos, self.offset),
            -self.amplitude * omega * sin,
        )
    }

    fn deck(self, name: &str) -> String {
        format!(
            "v{name} {name} 0 dc {} sin({} {} {} 0 0 90)",
            self.offset + self.amplitude,
            self.offset,
            self.amplitude,
            self.frequency,
        )
    }
}

const DRIVES: [Harmonic; 4] = [
    Harmonic {
        offset: 1.2,
        amplitude: 0.4,
        frequency: 73e3,
    },
    Harmonic {
        offset: -0.5,
        amplitude: -0.2,
        frequency: 41e3,
    },
    Harmonic {
        offset: 3.3,
        amplitude: 0.3,
        frequency: 23e3,
    },
    Harmonic {
        offset: -1.7,
        amplitude: 0.1,
        frequency: 17e3,
    },
];

#[derive(Clone, Copy)]
struct Mode {
    common: bool,
    buffered: bool,
}

impl Mode {
    const fn capacitance(self) -> f64 {
        if self.common {
            2. * RAIL_CAP
        } else {
            2. * (RAIL_CAP + DIFF_CAP)
        }
    }

    // Command, rail forcing, rail forcing derivative.
    fn forcing(self, time: f64) -> (f64, f64, f64) {
        let [(vp, _), (vn, _), (dd, ddd), (ss, dss)] = DRIVES.map(|drive| drive.sample(time));
        if self.common {
            ((-2_f64).mul_add(ss, vp + vn), dd - ss, ddd - dss)
        } else {
            (vp - vn, 0., 0.)
        }
    }

    fn initial(self) -> State {
        let (u, rail, _) = self.forcing(0.);
        let g = GMIN * self.capacitance();
        let loaded = g.mul_add(rail, u) / (1. + g);
        let (v, load) = if self.buffered {
            (u, 0.)
        } else {
            (loaded, g * (loaded - rail))
        };
        // The exact equilibrium of the observable canonical phase filter.
        [
            Z[1].mul_add(load, A[1].mul_add(v, -B * u)),
            Z[2].mul_add(load, A[2] * v),
            v,
            loaded,
        ]
    }

    fn derivative(self, time: f64, state: State) -> State {
        let (u, rail, rail_rate) = self.forcing(time);
        let [x0, x1, v, buffer] = state;
        let cap = self.capacitance();
        let open_rate = PHASE_SCALE * (-A[2]).mul_add(v, x1);
        let (phase_rate, load, buffer_rate) = if self.buffered {
            // FT's ideal input isolates the preceding phase filter.
            let drive = GMIN.mul_add(rail - buffer, rail_rate);
            (
                open_rate,
                0.,
                cap.mul_add(drive, v - buffer) / (POLE_CAP + cap),
            )
        } else {
            // Eliminate the capacitive current from the last phase equation.
            // Unlike an unloaded transfer, its own output rate appears on
            // both sides of the physical equation.
            let coupled = PHASE_SCALE * Z[2] * cap;
            let drive = GMIN.mul_add(rail - v, rail_rate);
            let rate = coupled.mul_add(drive, open_rate) / (1. + coupled);
            let load = cap * (rate - drive);
            (rate, load, 0.)
        };
        [
            PHASE_SCALE * (-Z[0]).mul_add(load, (-A[0]).mul_add(v, B * u)),
            PHASE_SCALE * (-Z[1]).mul_add(load, (-A[1]).mul_add(v, B.mul_add(u, x0))),
            phase_rate,
            buffer_rate,
        ]
    }

    const fn sensed(self, state: State) -> f64 {
        state[if self.buffered { 3 } else { 2 }]
    }

    fn integrate(self, state: &mut State, start: f64, end: f64) {
        // At most 0.5 ns: independent RK4 error is negligible compared with
        // the 5 ns and 10 ns integration companions under qualification.
        let mut time = start;
        loop {
            let remaining = end - time;
            if remaining <= 0. {
                break;
            }
            let dt = remaining.min(0.5e-9);
            let midpoint = dt.mul_add(0.5, time);
            let k1 = self.derivative(time, *state);
            let shifted = |k: State, h: f64| std::array::from_fn(|i| h.mul_add(k[i], state[i]));
            let k2 = self.derivative(midpoint, shifted(k1, dt * 0.5));
            let k3 = self.derivative(midpoint, shifted(k2, dt * 0.5));
            let k4 = self.derivative(time + dt, shifted(k3, dt));
            for i in 0..state.len() {
                let average = 2_f64.mul_add(k2[i] + k3[i], k1[i] + k4[i]) / 6.;
                state[i] = dt.mul_add(average, state[i]);
            }
            time += dt;
        }
    }
}

#[test]
fn coupled_phase_transient_matches_independent_loaded_ode() -> SpiceResult<()> {
    let body = ["plus", "minus", "dd", "ss"]
        .into_iter()
        .zip(DRIVES)
        .map(|(name, drive)| drive.deck(name))
        .collect::<Vec<_>>()
        .join("\n");
    let context = AnalysisContext {
        gmin: GMIN,
        reltol: 1e-8,
        ..Default::default()
    };
    for buffered in [false, true] {
        let material = PreparedDifferentialInput::prepare(spec(true, buffered))?;
        let modes = [
            Mode {
                common: true,
                buffered,
            },
            Mode {
                common: false,
                buffered,
            },
        ];
        for method in ["method=trap", "method=gear"] {
            let mut c = circuit(&body, &material)?;
            let plot = run(
                &mut c,
                AnalysisKind::Transient,
                &["5n", "30u", "0", "5n", method],
                &context,
            )?;
            let mut states = modes.map(Mode::initial);
            let mut previous = 0.;
            let mut max_voltage: f64 = 0.;
            let mut max_rail: f64 = 0.;
            for index in 0..plot.point_count() {
                let t = at(&plot, "time", index).re;
                for (mode, state) in modes.into_iter().zip(&mut states) {
                    mode.integrate(state, previous, t);
                }
                previous = t;
                let [sum, diff] = std::array::from_fn(|i| modes[i].sensed(states[i]));
                for (name, expected) in [
                    ("v(senseplus)", sum.midpoint(diff)),
                    ("v(senseminus)", sum.midpoint(-diff)),
                ] {
                    let actual = at(&plot, name, index).re;
                    max_voltage = max_voltage.max((actual - expected).abs());
                }
                let (_, rail, rail_rate) = modes[0].forcing(t);
                let sum_rate = modes[0].sensed(modes[0].derivative(t, states[0]));
                let upper = -RAIL_CAP
                    * GMIN.mul_add(
                        2_f64.mul_add(rail, -sum),
                        2_f64.mul_add(rail_rate, -sum_rate),
                    );
                for (name, expected) in [("i(vdd)", upper), ("i(vss)", -upper)] {
                    let actual = at(&plot, name, index).re;
                    max_rail = max_rail.max((actual - expected).abs());
                }
                for name in ["i(vplus)", "i(vminus)"] {
                    assert!(at(&plot, name, index).magnitude() < 1e-12);
                }
            }
            assert!(plot.point_count() > 1000);
            eprintln!(
                "{method} buffered={buffered}: max voltage {max_voltage:e} V, max rail {max_rail:e} A"
            );
            assert!(
                max_voltage <= 2e-5,
                "{method} buffered={buffered}: {max_voltage:e} V"
            );
            assert!(
                max_rail <= 3e-6,
                "{method} buffered={buffered}: {max_rail:e} A"
            );
        }
    }
    Ok(())
}

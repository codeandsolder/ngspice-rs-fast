//! Independently measured static, transient and thermal-loss witnesses.
use super::{at, simulate};
use ngspice_rs::{
    analysis::Plot,
    devices::noise::BOLTZMANN,
    primitives::{Complex, SpiceResult},
};

fn rows<const N: usize>(text: &str) -> Vec<[&str; N]> {
    text.lines()
        .skip(1)
        .map(|row| row.split(',').collect::<Vec<_>>().try_into().unwrap())
        .collect()
}

fn real(field: &str) -> f64 {
    field.parse().unwrap()
}

fn complex(fields: &[&str]) -> Complex {
    Complex::new(real(fields[0]), real(fields[1]))
}

fn compare(actual: Complex, expected: Complex, relative: f64, absolute: f64, row: &[&str]) {
    let error = (actual - expected).magnitude();
    assert!(
        error <= relative.mul_add(expected.magnitude(), absolute),
        "{row:?}: {actual:?} != {expected:?}; error {error:e}"
    );
}

#[test]
fn measured_winding_controls_match_biased_nonlinear_derivative() -> SpiceResult<()> {
    let data = rows::<9>(include_str!("../fixtures/native-winding-bias/controls.csv"));
    for group in data.chunk_by(|a, b| a[..4] == b[..4]) {
        let [m, rs, gmin, phase, ..] = group[0];
        let analysis = if phase == "op" {
            ".op"
        } else {
            ".ac lin 3 100 300"
        };
        let plot = &simulate(&format!(
            "vdrive p 0 dc 1m ac 1\n\
             ldut p 0 1m m={m} pn_rseries={rs} pn_bias_rseries_gmin=1 pn_control=0\n\
             btest sense 0 v=i(ldut)*i(ldut)\nrload sense 0 1\n\
             .option gmin={gmin}\n{analysis}"
        ))?[0];
        assert_eq!(plot.point_count(), group.len());
        for (index, row) in group.iter().enumerate() {
            if phase == "ac" {
                compare(
                    at(plot, "frequency", index),
                    Complex::real(real(row[4])),
                    0.,
                    1e-12,
                    row,
                );
            }
            compare(
                at(plot, "i(ldut)", index),
                complex(&row[5..7]),
                1e-9,
                1e-12,
                row,
            );
            compare(
                at(plot, "v(sense)", index),
                complex(&row[7..9]),
                1e-9,
                1e-12,
                row,
            );
        }
    }
    Ok(())
}

fn interpolated(plot: &Plot, times: &[f64], name: &str, time: f64) -> Complex {
    let index = times.partition_point(|&t| t < time);
    if index == 0 {
        assert!((times[0] - time).abs() <= 1e-15);
        return at(plot, name, 0);
    }
    if index == times.len() {
        assert!((times[index - 1] - time).abs() <= 1e-15);
        return at(plot, name, index - 1);
    }
    let before = at(plot, name, index - 1);
    let after = at(plot, name, index);
    let fraction = (time - times[index - 1]) / (times[index] - times[index - 1]);
    before + Complex::real(fraction) * (after - before)
}

#[test]
fn measured_coupled_bias_and_physical_flux() -> SpiceResult<()> {
    let data = rows::<10>(include_str!("../fixtures/native-winding-bias/coupled.csv"));
    for group in data.chunk_by(|a, b| a[..3] == b[..3]) {
        let [m, rs, phase, ..] = group[0];
        let analysis = match phase {
            "op" => ".op",
            "ac" => ".ac lin 3 100 300",
            "tran" => ".tran 1n 2u 0 1n",
            "tran-uic" => ".tran 1n 2u 0 1n uic",
            _ => panic!("invalid reference phase: {phase}"),
        };
        let plot = &simulate(&format!(
            "vdrive p 0 dc 1m ac 1\n\
             ldut p 0 1m m={m} pn_rseries={rs} pn_bias_rseries_gmin=1\n\
             lsecond s 0 4m pn_bias_rseries_gmin=1\nk1 ldut lsecond .6\n\
             rload s 0 5\n.option gmin=1m\n{analysis}"
        ))?[0];
        let transient = phase.starts_with("tran");
        let times = if transient {
            (0..plot.point_count())
                .map(|i| at(plot, "time", i).re)
                .collect()
        } else {
            assert_eq!(plot.point_count(), group.len());
            Vec::new()
        };
        // The reference labels a backward-Euler 0.1 ns startup step
        // as t=0 under UIC. Prove that step from both winding equations
        // before aligning the subsequent measured physical time.
        let startup_step = if phase == "tran-uic" {
            let initial = group[0];
            assert_eq!(real(initial[3]), 0.);
            let primary = real(initial[4]);
            let secondary = real(initial[6]);
            let l1 = 1e-3 / real(m);
            let l2 = 4e-3;
            let mutual = 0.6 * (l1 * l2).sqrt();
            let step = 1e-10;
            let resistance = real(rs) / real(m);
            let primary_flux = l1.mul_add(primary, mutual * secondary);
            let secondary_flux = mutual.mul_add(primary, l2 * secondary);
            compare(
                Complex::real(primary_flux),
                Complex::real(step * resistance.mul_add(-primary, 1e-3)),
                1e-12,
                1e-26,
                &initial,
            );
            compare(
                Complex::real(secondary_flux),
                Complex::real(-step * 5. * secondary),
                1e-8,
                1e-26,
                &initial,
            );
            step
        } else {
            0.
        };
        for (index, row) in group.iter().enumerate() {
            let time = real(row[3]) + startup_step;
            if phase == "tran-uic" && index == 0 {
                continue;
            }
            if phase == "ac" {
                compare(
                    at(plot, "frequency", index),
                    Complex::real(time),
                    0.,
                    1e-12,
                    row,
                );
            }
            for (name, expected, absolute) in [
                ("i(ldut)", complex(&row[4..6]), 1e-12),
                ("i(lsecond)", complex(&row[6..8]), 1e-12),
                ("v(s)", complex(&row[8..10]), 1e-10),
            ] {
                let (actual, relative) = if transient {
                    (interpolated(plot, &times, name, time), 2e-7)
                } else {
                    (at(plot, name, index), 1e-9)
                };
                compare(actual, expected, relative, absolute, row);
            }
        }
    }
    Ok(())
}

#[test]
fn measured_signed_storage_noise_power() -> SpiceResult<()> {
    let data = rows::<9>(include_str!("../fixtures/native-winding-bias/thermal.csv"));
    for group in data.chunk_by(|a, b| a[..6] == b[..6]) {
        let [kind, sign, m, rs, rp, temp, ..] = group[0];
        let value = real(sign) * if kind == "C" { 1e-6 } else { 1e-3 };
        let (device, shunt, magnitude) = if kind == "C" {
            ("cdut", "pn_rstorage_shunt", "pn_rstorage_shunt_noise_abs")
        } else {
            ("ldut", "pn_rparallel", "pn_rparallel_noise_abs")
        };
        let plot = &simulate(&format!(
            "vdrive source 0 dc 1 ac 1\nrsrc source p 2\n\
             {device} p 0 {value:e} m={m} temp={temp} pn_rseries={rs} \
             pn_rseries_noise_abs=1 {shunt}={rp} {magnitude}=1\n\
             .temp 27\n.noise v(p) vdrive lin 3 100 300"
        ))?[0];
        assert_eq!(plot.point_count(), group.len());
        for (index, row) in group.iter().enumerate() {
            compare(
                at(plot, "frequency", index),
                Complex::real(real(row[6])),
                0.,
                1e-12,
                row,
            );
            for (name, field) in [("onoise_spectrum", row[7]), ("inoise_spectrum", row[8])] {
                let amplitude = at(plot, name, index).re;
                // Convert the measured SI density to the native historical
                // Boltzmann constant, not a fitted simulator coefficient.
                let expected = real(field) * BOLTZMANN / 1.380_649e-23;
                compare(
                    Complex::real(amplitude * amplitude),
                    Complex::real(expected),
                    2e-8,
                    1e-30,
                    row,
                );
            }
        }
    }
    Ok(())
}

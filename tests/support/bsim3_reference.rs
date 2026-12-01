//! Independent body derivatives from physical DC and charge observations.
//!
//! The native BSIM3 source has known derivative inconsistencies in its
//! body-potential clamp and CTM `VdseffCV` product rule. Differentiating the
//! stored quantities in C itself avoids reproducing the erroneous derivative.
use model_compact_intrinsic::bsim3v33::Bias;
use ngspice_conformance::{
    ngspice::Scratch,
    process::{ProcessLimits, run},
};
use std::{fmt::Write as _, fs, path::Path};

/// Independent intrinsic body-bias derivative experiment evaluated by the C reference.
pub struct BodyProbe<'a> {
    /// Path to the pinned ngspice executable.
    pub binary: &'a Path,
    /// Complete model card for the measured device.
    pub model: &'a str,
    /// Instance parameter assignments for the reference MOS.
    pub instance: &'a str,
    /// Reference circuit temperature in degrees Celsius.
    pub temperature: f64,
    /// Sign converting oriented intrinsic voltages to physical node voltages.
    pub polarity: i8,
    /// Intrinsic drain, gate and body bias coordinates.
    pub bias: Bias,
}

/// The two nested four-point one-sided stencils stay within the physical
/// body-bias branch. RSH is zeroed to reproduce the measured *intrinsic*
/// coordinates; CGBO and the three junction capacitances are zeroed so body charge differences contain only
/// intrinsic capacitance. Gate-source/drain overlap charge is constant.
impl BodyProbe<'_> {
    pub(super) fn derivatives<const N: usize>(
        &self,
        asks: [&str; N],
        absolute_resolution: f64,
    ) -> [f64; N] {
        let sign = f64::from(self.polarity);
        let body = self.bias.vbs - self.bias.vds.min(0.);
        let h: f64 = if body >= 0. { 1e-4 } else { -1e-4 };
        let mut deck = format!(
            "BSIM3 intrinsic body derivative\nvd d 0 {:e}\nvg g 0 {:e}\nvs s 0 0\nvb b 0 {:e}\nm1 d g s b nn {}\n{} rsh=0 cgbo=0 cj=0 cjsw=0 cjswg=0\n.options temp={} tnom=27 reltol=1e-10 abstol=1e-17 vntol=1e-12\n.control\nset numdgt=17\n",
            sign * self.bias.vds,
            sign * self.bias.vgs,
            sign * self.bias.vbs,
            self.instance,
            self.model,
            self.temperature
        );
        let query = asks.map(|name| format!("@m1[{name}]")).join(" ");
        for (index, offset) in [0., 0.5, 1., 1.5, 2., 3.].into_iter().enumerate() {
            let voltage = sign * h.mul_add(offset, self.bias.vbs);
            writeln!(
                deck,
                "alter vb = {voltage:.17e}\nop\necho FD{index}\nprint {query}"
            )
            .unwrap();
        }
        deck.push_str("quit\n.endc\n.end\n");
        let directory = Scratch::new("c-bsim3-body-derivative").unwrap();
        fs::write(directory.path().join("probe.cir"), deck).unwrap();
        let output = run(
            self.binary,
            directory.path(),
            &["-b", "probe.cir"],
            ProcessLimits::ORACLE,
        )
        .unwrap();
        let log = String::from_utf8_lossy(&output.stdout);
        assert!(
            output.status.success() && !log.contains("aborted"),
            "{log}\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let mut values = [[f64::NAN; N]; 6];
        let mut sample = None;
        for line in log.lines() {
            if let Some(index) = line
                .trim()
                .strip_prefix("FD")
                .and_then(|v| v.parse::<usize>().ok())
            {
                assert!(index < values.len());
                sample = Some(index);
            } else if let Some(index) = sample
                && let Some((name, value)) = line.trim().split_once(" = ")
                && let Some(name) = name
                    .strip_prefix("@m1[")
                    .and_then(|name| name.strip_suffix(']'))
                && let Some(column) = asks.iter().position(|&ask| ask == name)
            {
                values[index][column] = value.trim().parse::<f64>().unwrap();
            }
        }
        std::array::from_fn(|column| {
            let y = values.map(|row| row[column]);
            assert!(
                y.iter().all(|v| v.is_finite()),
                "missing {}: {log}",
                asks[column]
            );
            let derivative = |a: usize, b: usize, c: usize, step: f64| {
                2.0f64.mul_add(
                    y[c] - y[0],
                    9.0f64.mul_add(-(y[b] - y[0]), 18. * (y[a] - y[0])),
                ) / (6. * step)
            };
            let coarse: f64 = derivative(2, 4, 5, h);
            let fine: f64 = derivative(1, 2, 3, h * 0.5);
            let roundoff =
                256. * f64::EPSILON * y.iter().map(|x| x.abs()).fold(0., f64::max) / h.abs();
            // Reserve at most a small fraction of the comparison absolute floor for
            // stencil resolution, including genuinely negligible derivatives.
            // Reject unresolved numerical differentiation, rather than enlarge
            // the physical comparison tolerance to accept a bad derivative.
            assert!(
                (fine - coarse).abs()
                    <= 2e-5f64.mul_add(fine.abs(), roundoff) + absolute_resolution,
                "unresolved C derivative {}: {fine:e} vs {coarse:e}",
                asks[column]
            );
            fine
        })
    }
}

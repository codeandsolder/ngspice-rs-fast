use model_kernel_bipolar::{
    Temperature,
    vbic::{
        binding::{self, Assignment, Value},
        device::{Layout, Node, Prepared},
    },
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn scalar(name: &str, value: f64) -> Assignment<'_> {
    Assignment {
        name,
        value: Value::Scalar(value),
    }
}
fn model(
    polarity: &str,
    mask: u8,
    phase: bool,
    heat: bool,
) -> Result<binding::Model, binding::Error> {
    let mut values = vec![
        scalar("rci", 3.),
        scalar("rbi", 5.),
        scalar("rbp", 7.),
        scalar("is", 4.81e-17),
        scalar("nf", 1.018),
        scalar("nr", 1.01),
        scalar("vef", 189.),
        scalar("ver", 5.3),
        scalar("ikf", 0.009),
        scalar("ikr", 0.01),
        scalar("ibei", 2e-18),
        scalar("ibci", 1e-16),
        scalar("isp", 1e-16),
        scalar("ibeip", 1e-17),
        scalar("ibcip", 1e-17),
        scalar("cje", 1e-12),
        scalar("cjc", 0.5e-12),
        scalar("cjep", 0.1e-12),
        scalar("cjcp", 0.2e-12),
        scalar("tf", 10e-12),
        scalar("tr", 1e-9),
        scalar("avc1", 0.01),
        scalar("avc2", 10.),
        scalar("gamm", 0.1),
        scalar("vo", 0.5),
        scalar("hrcf", 0.5),
        scalar("td", if phase { 2e-12 } else { 0. }),
    ];
    if heat {
        values.extend([
            scalar("rth", 200.),
            scalar("cth", 2e-10),
            scalar("xrcx", 0.8),
            scalar("xrci", 1.2),
            scalar("xrbx", 1.1),
            scalar("xrbi", 0.9),
            scalar("xrbp", 0.7),
            scalar("xre", 0.5),
            scalar("xrs", 1.0),
            scalar("tnf", 0.001),
            scalar("tavc", 0.002),
            scalar("xikf", 0.7),
            scalar("xvo", 0.5),
            scalar("wbe", 0.6),
            scalar("qco", 3e-16),
        ]);
    }
    for (index, (name, value)) in [("rcx", 2.), ("rbx", 4.), ("re", 1.), ("rs", 6.)]
        .into_iter()
        .enumerate()
    {
        if mask & (1 << index) != 0 {
            values.push(scalar(name, value));
        }
    }
    binding::model(polarity, 9., &values)
}
fn initial(layout: Layout, sign: f64, bias: [f64; 4]) -> Vec<f64> {
    let mut values = vec![0.; layout.count()];
    for node in Node::ALL {
        let source = match node {
            Node::C | Node::Cx | Node::Ci | Node::Bp => 0,
            Node::B | Node::Bx | Node::Bi => 1,
            Node::E | Node::Ei => 2,
            Node::S | Node::Si => 3,
        };
        values[layout.node(node)] = sign * bias[source];
    }
    values
}

pub(super) fn bench() -> TestResult {
    use model_kernel_bipolar::vbic::shared;
    for (mask, phase, heat) in [(0, false, false), (15, false, false), (15, true, true)] {
        let model = model("npn", mask, phase, heat)?;
        let ambient = Temperature::new(300.15)?;
        let reference = binding::instance(&[])?;
        let direct = Prepared::new(&model, reference, ambient)?;
        let a = shared::artifact(&model, ambient, reference)?;
        let values = a
            .descriptor()
            .parameters
            .iter()
            .map(|p| p.default)
            .collect::<Vec<_>>();

        let layout = direct.layout();
        let mut x = initial(layout, 1., [1.2, 0.75, 0., -0.1]);
        if let Some([first, second]) = layout.phase_rows() {
            x[first] = 0.001;
            x[second] = 0.002;
        }
        if let Some(row) = layout.thermal_row() {
            x[row] = 330.;
        }
        super::evaluate("vbic", &a, &values, &x)?;
    }
    Ok(())
}

use model_kernel_bipolar::{
    Temperature,
    hicum2::{
        Polarity,
        artifact::Model,
        instance::Options,
        shared,
        temperature::Nominal,
        topology::{Node, Resistor},
    },
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn nominal(mask: u8, nqs: bool, polarity: Polarity) -> Nominal {
    let mut model = Nominal::source_defaults();
    model.polarity = polarity;
    for resistor in Resistor::ALL {
        let value = if mask & (1 << resistor.index()) == 0 {
            0.
        } else {
            3.
        };
        match resistor {
            Resistor::Rbx => model.auxiliary.rbx = value,
            Resistor::Rbi => model.auxiliary.rbi0 = value,
            Resistor::Rcx => model.auxiliary.rcx = value,
            Resistor::Re => model.auxiliary.re = value,
            Resistor::Rsu => model.auxiliary.rsu = value,
        }
    }
    model.transport.flcomp = 2.3;
    model.transport.t0 = 5e-12;
    model.auxiliary.flnqs = nqs;
    model.noise.correlated = true;
    model.noise.alit = 0.5;
    model.noise.alqf = 0.5;
    model
}

pub(super) fn bench() -> TestResult {
    for (mask, nqs, heat) in [(0, false, false), (31, false, false), (31, true, true)] {
        let mut nominal = nominal(mask, nqs, Polarity::Npn);
        if heat {
            nominal.auxiliary.flsh = 2;
            nominal.auxiliary.rth = 200.;
            nominal.auxiliary.cth = 1e-9;
        }
        let model = Model::new(&nominal, None)?;
        let ambient = Temperature::new(300.15)?;
        let options = Options::default();
        let direct = model.bind(ambient, options)?;
        let layout = direct.layout();
        let a = shared::artifact(&model, ambient, options)?;
        let values = a
            .descriptor()
            .parameters
            .iter()
            .map(|p| p.default)
            .collect::<Vec<_>>();

        let mut x = vec![0.; layout.count()];
        for node in Node::ALL {
            x[layout.node(node)] = match node {
                Node::B | Node::Bp | Node::Bi => 0.72,
                Node::C | Node::Ci => 1.,
                _ => 0.,
            };
        }
        for (i, v) in [1e-4, 2e-4, 1e-14].into_iter().enumerate() {
            if let Some(row) = layout.nqs_slot(i) {
                x[row] = v;
            }
        }
        if let Some(row) = layout.thermal_slot() {
            x[row] = 330.;
        }
        super::evaluate("hicum", &a, &values, &x)?;
    }
    Ok(())
}

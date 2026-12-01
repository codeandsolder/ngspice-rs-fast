//! Shared native NQS physical-germ witness for BSIM3 and BSIM4.
use crate::devices::physical_dae::PhysicalDaeTaylor;
use crate::devices::{Circuit, Limit, ModelContext, PreparedRun, StateHistory, TransientTiming};
use crate::maths::Vector;
use crate::netlist::{Parser, source::parse_deck_text};
use crate::primitives::SpiceResult;
use std::path::Path;

pub(in crate::devices) struct Fixture {
    pub circuit: Circuit,
    pub rows: [usize; 4],
    pub state: Vec<Vector>,
    pub model: ModelContext,
    pub hot: ModelContext,
    pub timing: TransientTiming,
    pub before: StateHistory,
}

pub(in crate::devices) struct Trace {
    pub first: PhysicalDaeTaylor,
    pub changed: PhysicalDaeTaylor,
    pub again: PhysicalDaeTaylor,
}

impl Fixture {
    pub(in crate::devices) fn new(path: &Path, deck: &str) -> SpiceResult<Self> {
        let deck = Parser::new().parse_deck(&parse_deck_text(path, deck))?;
        let circuit = Circuit::from_netlist(&deck)?;
        let rows = ["d", "g", "s", "m1#charge"].map(|name| {
            circuit
                .unknowns()
                .node_row(circuit.nodes().get(name).unwrap())
                .unwrap()
        });
        let [drain, gate, source, deficit] = rows;
        let mut state = vec![Vector::zeros(circuit.unknown_count()); 3];
        // Exact source/drain exchange with nonzero common-mode and deficit.
        for (row, value, slope) in [
            (drain, -0.4, -0.01),
            (source, -0.4, 0.),
            (gate, -2.5, -0.003),
            (deficit, 1.8e-6, -1e-7),
        ] {
            state[0].set(row, value)?;
            state[1].set(row, slope)?;
        }
        let before = circuit.state_history()?;
        Ok(Self {
            circuit,
            rows,
            state,
            model: ModelContext::default(),
            hot: ModelContext::new(85., 27.),
            timing: TransientTiming::new(1e-12, 1e-9, 1e-12)?,
            before,
        })
    }

    pub(in crate::devices) fn evaluate(&self, run: &PreparedRun<'_>) -> SpiceResult<Trace> {
        let evaluate = |model, side| {
            run.prepare_physical_dae(model, self.timing)?
                .evaluate_taylor_with_guards(&self.state, 0., 1e-12, side)
        };
        let first = evaluate(&self.model, Limit::Right)?;
        let left = evaluate(&self.model, Limit::Left)?;
        let changed = evaluate(&self.hot, Limit::Right)?;
        let again = evaluate(&self.model, Limit::Right)?;
        let guards = first.guards.as_ref().unwrap();
        assert!(!guards.is_empty());
        assert!(!guards.same_regions(left.guards.as_ref().unwrap()));
        assert!(guards.same_regions(again.guards.as_ref().unwrap()));
        assert_eq!(first.candidate_states, again.candidate_states);
        assert_eq!(self.before, self.circuit.state_history()?);
        Ok(Trace {
            first,
            changed,
            again,
        })
    }
}

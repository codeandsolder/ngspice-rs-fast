//! Shared metadata contract of the classic junction and heterostructure FETs.

// These families carry the same identity and startup fields and truncate
// against their two gate-charge histories, even when they also store QDS.
// The family supplies its actual arena size and gate-charge slot indices.
macro_rules! fet_identity {
    ($designator:literal, $count:expr, [$qgs:expr, $qgd:expr]) => {
        fn name(&self) -> &str {
            &self.name
        }
        fn designator(&self) -> char {
            $designator
        }
        fn terminals(&self) -> &[$crate::primitives::NodeId] {
            &self.terminals
        }
        fn is_nonlinear(&self) -> bool {
            true
        }
        fn has_start_settings(&self) -> bool {
            self.initial.off
        }
        fn state_count(&self) -> usize {
            $count
        }
        fn truncation_slots(&self) -> Vec<usize> {
            vec![$qgs, $qgd]
        }
    };
}

pub(in crate::devices) use fet_identity;

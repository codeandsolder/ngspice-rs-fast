//! Setup-time local coordinate quotient for OSDI collapse hints.

use std::collections::BTreeMap;

use model_prepare_osdi::schema::{Device, NodeKind as OsdiNodeKind, NodePair};

use crate::primitives::{
    DenseSets, NodeAppend, NodeId, NodeKind, SpiceError, SpiceResult, filled_vec,
};

/// Coordinate in the instance's finalized local topology. Ground has no MNA
/// row; connected terminals remain individually bound by the caller.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Coordinate {
    /// Eliminated ground coordinate.
    Ground,
    /// Index in the caller's ordered terminal bindings.
    Terminal(usize),
    /// Index in the instance's ordered internal unknowns.
    Internal(usize),
}

/// Immutable result of setup-time collapse hints.
#[derive(Debug, PartialEq, Eq)]
pub struct InstanceTopology {
    mapping: Vec<Coordinate>,
    internal: Vec<usize>,
    terminals: usize,
}

// Each connected terminal and ground anchor can belong to at most one
// component. The existing circuit disjoint-set primitive supplies the
// joins; anchors constrain them without depending on its root ordering.
fn collapse(sets: &mut DenseSets, anchors: &mut [Option<Coordinate>], first: usize, second: usize) {
    let a = sets.find(first);
    let b = sets.find(second);
    if a == b || (anchors[a].is_some() && anchors[b].is_some()) {
        return;
    }
    let anchor = anchors[a].or(anchors[b]);
    sets.union(a, b);
    anchors[sets.find(a)] = anchor;
}

impl InstanceTopology {
    pub(super) fn new(
        nodes: usize,
        terminals: usize,
        hints: &[NodePair],
        collapsed: &[bool],
    ) -> SpiceResult<Self> {
        if terminals > nodes || hints.len() != collapsed.len() {
            return Err(SpiceError::circuit("invalid OSDI collapse dimensions"));
        }
        let ground = nodes;
        let count = nodes
            .checked_add(1)
            .ok_or_else(|| SpiceError::circuit("OSDI topology size overflow"))?;
        let mut sets = DenseSets::new(count)?;
        let mut anchors = filled_vec(count, None, "OSDI topology anchors")?;
        for (index, anchor) in anchors.iter_mut().take(terminals).enumerate() {
            *anchor = Some(Coordinate::Terminal(index));
        }
        anchors[ground] = Some(Coordinate::Ground);
        for (hint, &active) in hints.iter().zip(collapsed) {
            let first = hint.first as usize;
            let second = hint.second.map_or(ground, |node| node as usize);
            if first >= nodes || hint.second.is_some() && second >= nodes {
                return Err(SpiceError::circuit("invalid OSDI collapse coordinate"));
            }
            if active {
                collapse(&mut sets, &mut anchors, first, second);
            }
        }
        let mut mapping = Vec::with_capacity(nodes);
        let mut internal = Vec::new();
        for (index, representative) in sets.into_labels().into_iter().take(nodes).enumerate() {
            let coordinate = *anchors[representative].get_or_insert_with(|| {
                let ordinal = internal.len();
                internal.push(index);
                Coordinate::Internal(ordinal)
            });
            mapping.push(coordinate);
        }
        Ok(Self {
            mapping,
            internal,
            terminals,
        })
    }

    pub(super) fn bind(
        &self,
        nodes: &mut NodeAppend<'_>,
        name: &str,
        terminals: &[NodeId],
        descriptor: &Device,
    ) -> SpiceResult<BoundTopology> {
        if terminals.len() != self.terminals
            || terminals.iter().any(|&node| nodes.node(node).is_none())
        {
            return Err(SpiceError::circuit("invalid OSDI circuit terminals"));
        }
        let state = StateLayout::new(descriptor)?;
        nodes.transaction(|nodes| {
            let mut hidden = Vec::with_capacity(self.internal.len());
            for &ordinal in &self.internal {
                let local = &descriptor.nodes[ordinal];
                let label = format!("{name}#osdi_{ordinal}_{}", local.name);
                if nodes.get(&label).is_some() {
                    return Err(SpiceError::circuit(format!(
                        "OSDI hidden coordinate collision: {label}"
                    )));
                }
                let node = nodes.intern(&label)?;
                let kind = match local.kind {
                    OsdiNodeKind::Potential => NodeKind::Internal,
                    OsdiNodeKind::Flow => NodeKind::BranchCurrent,
                };
                nodes.set_kind(node, kind)?;
                hidden.push(node);
            }
            let rows: Vec<_> = self
                .mapping
                .iter()
                .map(|coordinate| match *coordinate {
                    Coordinate::Ground => NodeId::GROUND,
                    Coordinate::Terminal(index) => terminals[index],
                    Coordinate::Internal(index) => hidden[index],
                })
                .collect();
            let jacobian = descriptor
                .jacobian
                .iter()
                .map(|entry| (rows[entry.row as usize], rows[entry.column as usize]))
                .collect();
            let (callback_rows, callback_indices) = compact_rows(&rows)?;
            Ok(BoundTopology {
                rows,
                callback_rows,
                callback_indices,
                jacobian,
                state,
            })
        })
    }

    /// Map every original descriptor node to its retained local coordinate.
    #[must_use = "the map identifies the surviving MNA coordinates"]
    pub fn mapping(&self) -> &[Coordinate] {
        &self.mapping
    }

    /// Original descriptor ordinals of retained internal unknowns, in
    /// allocation order. Use the original node metadata for units and kind.
    #[must_use = "these ordinals identify the internal unknowns to allocate"]
    pub fn internal_nodes(&self) -> &[usize] {
        &self.internal
    }
}

/// Final circuit-node binding in descriptor order. Entries targeting ground
/// are retained here so the native callback ABI is never renumbered.
#[derive(Debug)]
pub struct BoundTopology {
    rows: Vec<NodeId>,
    callback_rows: Vec<NodeId>,
    callback_indices: Vec<u32>,
    jacobian: Vec<(NodeId, NodeId)>,
    state: StateLayout,
}

// Reserve coordinate zero for ground, including devices with no grounded
// terminal. Aliased circuit nodes share a callback coordinate.
fn compact_rows(rows: &[NodeId]) -> SpiceResult<(Vec<NodeId>, Vec<u32>)> {
    let mut ordinals = BTreeMap::from([(NodeId::GROUND, 0)]);
    let mut coordinates = vec![NodeId::GROUND];
    let mut indices = Vec::with_capacity(rows.len());
    for &row in rows {
        let ordinal = match ordinals.entry(row) {
            std::collections::btree_map::Entry::Occupied(entry) => *entry.get(),
            std::collections::btree_map::Entry::Vacant(entry) => {
                let index = u32::try_from(coordinates.len())
                    .map_err(|_| SpiceError::circuit("OSDI callback coordinate overflow"))?;
                coordinates.push(row);
                *entry.insert(index)
            }
        };
        indices.push(ordinal);
    }
    Ok((coordinates, indices))
}

impl BoundTopology {
    /// Distinct circuit nodes in callback solution/RHS order. Coordinate
    /// zero is always ground, even when no descriptor node maps to it.
    #[must_use = "these rows gather solution values and scatter callback RHS values"]
    pub fn callback_rows(&self) -> &[NodeId] {
        &self.callback_rows
    }

    /// Compact callback solution/RHS index for each original descriptor node.
    #[must_use = "these indices initialize the native node mapping"]
    pub fn callback_indices(&self) -> &[u32] {
        &self.callback_indices
    }

    /// Circuit node IDs for the original descriptor coordinates.
    #[must_use = "callback node ordinals must map to these circuit nodes"]
    pub fn rows(&self) -> &[NodeId] {
        &self.rows
    }

    /// Circuit node pairs in original sparse Jacobian-entry order. Multiple
    /// entries can map to the same pair; their contributions must accumulate.
    #[must_use = "the sparse callback entries use these row and column IDs"]
    pub fn jacobian(&self) -> &[(NodeId, NodeId)] {
        &self.jacobian
    }

    /// Per-instance callback and charge-history state slots.
    #[must_use = "the engine reserves and binds the described state slots"]
    pub const fn state(&self) -> &StateLayout {
        &self.state
    }
}

/// State-slot layout independent of the actual simulator history allocation.
///
/// Callback-managed state occupies the leading slots. Each original reactive
/// residual then owns a charge/current pair, even when its node is collapsed:
/// the native reference integrates each such residual independently.
#[derive(Debug)]
pub struct StateLayout {
    callback_count: usize,
    charge_slots: Vec<Option<[usize; 2]>>,
    bound_step_slot: Option<usize>,
    total: usize,
}

impl StateLayout {
    pub(super) fn new(descriptor: &Device) -> SpiceResult<Self> {
        let callback_count = descriptor.instance.states as usize;
        let mut total = callback_count;
        let mut charge_slots = Vec::with_capacity(descriptor.nodes.len());
        for node in &descriptor.nodes {
            if node.reactive_offset.is_some() {
                let next = total
                    .checked_add(2)
                    .ok_or_else(|| SpiceError::circuit("OSDI history state count overflow"))?;
                charge_slots.push(Some([total, next - 1]));
                total = next;
            } else {
                charge_slots.push(None);
            }
        }
        let bound_step_slot = descriptor.instance.bound_step.map(|_| total);
        if bound_step_slot.is_some() {
            total = total
                .checked_add(1)
                .ok_or_else(|| SpiceError::circuit("OSDI bound-step state count overflow"))?;
        }
        Ok(Self {
            callback_count,
            charge_slots,
            bound_step_slot,
            total,
        })
    }

    /// Callback-managed scalar state slots occupy `0..callback_count`.
    #[must_use = "callback state indexes must not overlap charge history"]
    pub const fn callback_count(&self) -> usize {
        self.callback_count
    }

    /// Optional charge/current history slots for each original residual.
    #[must_use = "these slots associate integrated history with each residual"]
    pub fn charge_slots(&self) -> &[Option<[usize; 2]>] {
        &self.charge_slots
    }

    /// Optional trial-owned bound-step slot. Zero denotes an unbounded step;
    /// finite positive values are native timestep limits in seconds.
    #[must_use = "the bound is part of the disposable solver trial"]
    pub const fn bound_step_slot(&self) -> Option<usize> {
        self.bound_step_slot
    }

    /// Total scalar state reservation for this instance.
    #[must_use = "the circuit must reserve the entire instance state"]
    pub const fn total(&self) -> usize {
        self.total
    }
}

#[cfg(test)]
mod tests {
    use super::{Coordinate, InstanceTopology, compact_rows};
    use crate::primitives::NodeId;
    use model_prepare_osdi::schema::NodePair;

    const fn pair(first: u32, second: Option<u32>) -> NodePair {
        NodePair { first, second }
    }

    #[test]
    fn collapse_transitive_chains_cycles_and_ground() -> anyhow::Result<()> {
        use Coordinate::{Ground, Internal, Terminal};

        let hints = [
            pair(4, Some(3)),
            pair(3, Some(1)),
            pair(4, Some(1)),
            pair(5, Some(6)),
            pair(6, None),
            pair(5, None),
            pair(7, Some(8)),
        ];
        let topology = InstanceTopology::new(9, 2, &hints, &[true; 7])?;

        assert_eq!(
            topology.mapping(),
            [
                Terminal(0),
                Terminal(1),
                Internal(0),
                Terminal(1),
                Terminal(1),
                Ground,
                Ground,
                Internal(1),
                Internal(1),
            ]
        );
        assert_eq!(topology.internal_nodes(), [2, 7]);
        Ok(())
    }

    #[test]
    fn retain_distinct_connected_terminals_and_ignore_inactive_hints() -> anyhow::Result<()> {
        use Coordinate::{Ground, Internal, Terminal};

        let hints = [
            pair(0, Some(1)),
            pair(0, None),
            pair(2, Some(0)),
            pair(2, Some(1)),
            pair(3, None),
            pair(3, Some(1)),
            pair(4, Some(0)),
        ];
        let topology =
            InstanceTopology::new(5, 2, &hints, &[true, true, true, true, true, true, false])?;

        assert_eq!(
            topology.mapping(),
            [Terminal(0), Terminal(1), Terminal(0), Ground, Internal(0)]
        );
        assert_eq!(topology.internal_nodes(), [4]);
        Ok(())
    }

    #[test]
    fn omitted_terminal_is_an_internal_unknown_until_collapsed() -> anyhow::Result<()> {
        use Coordinate::{Internal, Terminal};

        let topology = InstanceTopology::new(4, 1, &[pair(2, Some(1))], &[true])?;

        assert_eq!(
            topology.mapping(),
            [Terminal(0), Internal(0), Internal(0), Internal(1)]
        );
        assert_eq!(topology.internal_nodes(), [1, 3]);
        Ok(())
    }

    #[test]
    fn compact_callback_indices_preserve_ground_and_aliases() -> anyhow::Result<()> {
        let rows = [
            NodeId::new(4),
            NodeId::new(19),
            NodeId::new(4),
            NodeId::GROUND,
        ];
        let (coordinates, indices) = compact_rows(&rows)?;
        assert_eq!(
            coordinates,
            [NodeId::GROUND, NodeId::new(4), NodeId::new(19)]
        );
        assert_eq!(indices, [1, 2, 1, 0]);
        let (coordinates, indices) = compact_rows(&rows[..3])?;
        assert_eq!(
            coordinates,
            [NodeId::GROUND, NodeId::new(4), NodeId::new(19)]
        );
        assert_eq!(indices, [1, 2, 1]);
        Ok(())
    }

    #[test]
    fn rejects_malformed_dimensions_and_coordinates() {
        assert!(InstanceTopology::new(1, 2, &[], &[]).is_err());
        assert!(InstanceTopology::new(1, 1, &[pair(0, None)], &[]).is_err());
        assert!(InstanceTopology::new(1, 1, &[pair(1, None)], &[false]).is_err());
        assert!(InstanceTopology::new(1, 1, &[pair(0, Some(1))], &[true]).is_err());
    }
}

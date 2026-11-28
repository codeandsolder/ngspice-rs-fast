//! Typed voltage relations and ordered, path-local consistency checks.
use super::{RowHint, failure};
use crate::devices::Circuit;
use crate::maths::Vector;
use crate::primitives::disjoint::DenseSets;
use crate::primitives::{NodeId, Real, SpiceResult};

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct AbsoluteRow(pub(super) usize);

/// Ground never occupies an MNA row.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum VoltageVertex {
    Ground,
    Node(AbsoluteRow),
}

impl VoltageVertex {
    pub(super) fn bind(circuit: &Circuit, node: NodeId) -> SpiceResult<Self> {
        Ok(circuit
            .unknowns()
            .checked_node_row(node)?
            .map_or(Self::Ground, |row| Self::Node(AbsoluteRow(row))))
    }

    const fn index(self) -> usize {
        match self {
            Self::Ground => 0,
            Self::Node(AbsoluteRow(row)) => row + 1,
        }
    }
}

#[derive(Clone, Copy)]
pub(super) enum Origin<'a> {
    Device(&'a str),
    Hint(&'a RowHint),
}

impl std::fmt::Display for Origin<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Device(name) => f.write_str(name),
            Self::Hint(hint) => write!(f, ".ic V({}) at {}", hint.node, hint.location),
        }
    }
}

#[derive(Clone, Copy)]
enum Voltage {
    Known(Real),
    Controlled,
}

#[derive(Clone, Copy)]
struct Relation<'a> {
    positive: VoltageVertex,
    negative: VoltageVertex,
    voltage: Voltage,
    origin: Origin<'a>,
}

pub(super) enum Join {
    Tree,
    Cycle { expected: Real },
}

/// Voltage-specific adjacency. Separate positive and negative incidence
/// lists retain the established diagnostic traversal: positive-side links
/// newest first, then negative-side links newest first. Self-links appear once.
struct Relations<'a> {
    heads: Vec<[usize; 2]>,
    edges: Vec<LinkedRelation<'a>>,
}

struct LinkedRelation<'a> {
    relation: Relation<'a>,
    next: [usize; 2],
}

impl<'a> Relations<'a> {
    const END: usize = usize::MAX;

    fn new(vertices: usize) -> SpiceResult<Self> {
        Ok(Self {
            heads: crate::primitives::filled_vec(vertices, [Self::END; 2], "voltage incidence")?,
            edges: Vec::new(),
        })
    }

    fn add(&mut self, relation: Relation<'a>) -> SpiceResult<usize> {
        self.edges
            .try_reserve(1)
            .map_err(|error| failure(format!("cannot allocate voltage relation: {error}")))?;
        let edge = self.edges.len();
        let a = relation.positive.index();
        let b = relation.negative.index();
        self.edges.push(LinkedRelation {
            relation,
            next: [self.heads[a][0], self.heads[b][1]],
        });
        self.heads[a][0] = edge;
        self.heads[b][1] = edge;
        Ok(edge)
    }

    fn incident(&self, node: usize) -> impl Iterator<Item = (usize, usize, &Relation<'a>)> {
        let [mut positive, mut negative] = self.heads[node];
        std::iter::from_fn(move || {
            if let Some(link) = self.edges.get(positive) {
                let edge = positive;
                positive = link.next[0];
                return Some((link.relation.negative.index(), edge, &link.relation));
            }
            while let Some(link) = self.edges.get(negative) {
                let edge = negative;
                negative = link.next[1];
                let neighbor = link.relation.positive.index();
                if neighbor != node {
                    return Some((neighbor, edge, &link.relation));
                }
            }
            None
        })
    }
}

#[derive(Clone, Copy, Default)]
struct ForestNode {
    parent: Option<(usize, usize)>,
    depth: usize,
}

/// Root the numeric forest without storing weighted potentials. Joining
/// components re-roots only the smaller component (amortized O(n log n)).
/// A redundant relation then follows exactly its unique path, not an entire
/// connected component. Arithmetic is performed later in path order.
struct KnownForest {
    components: DenseSets,
    sizes: Vec<usize>,
    nodes: Vec<ForestNode>,
    pending: Vec<usize>,
    reverse: Vec<usize>,
}

impl KnownForest {
    fn new(vertices: usize) -> SpiceResult<Self> {
        Ok(Self {
            components: DenseSets::new(vertices)?,
            sizes: vec![1; vertices],
            nodes: vec![ForestNode::default(); vertices],
            pending: Vec::new(),
            reverse: Vec::new(),
        })
    }

    fn equiv(&self, a: VoltageVertex, b: VoltageVertex) -> bool {
        self.components.equiv(a.index(), b.index())
    }

    fn connect(
        &mut self,
        relations: &Relations<'_>,
        mut child: usize,
        mut parent: usize,
        edge: usize,
    ) {
        let mut small = self.components.find(child);
        let mut large = self.components.find(parent);
        if self.sizes[small] > self.sizes[large] {
            std::mem::swap(&mut small, &mut large);
            std::mem::swap(&mut child, &mut parent);
        }
        let size = self.sizes[small] + self.sizes[large];
        self.components.union(small, large);
        self.sizes[self.components.find(small)] = size;

        self.nodes[child] = ForestNode {
            parent: Some((parent, edge)),
            depth: self.nodes[parent].depth + 1,
        };
        self.pending.push(child);
        while let Some(node) = self.pending.pop() {
            let entry = self.nodes[node];
            for (next, edge, relation) in relations.incident(node) {
                if !matches!(relation.voltage, Voltage::Known(_))
                    || entry.parent.is_some_and(|(parent, _)| parent == next)
                {
                    continue;
                }
                // Known edges are acyclic. The new parent is the only edge
                // leading outside the smaller component.
                self.nodes[next] = ForestNode {
                    parent: Some((node, edge)),
                    depth: entry.depth + 1,
                };
                self.pending.push(next);
            }
        }
    }

    fn ascend(&self, node: usize) -> SpiceResult<(usize, usize)> {
        self.nodes[node]
            .parent
            .ok_or_else(|| failure("constraint forest path reached an unrelated root"))
    }

    fn path(&mut self, mut a: usize, mut b: usize, output: &mut Vec<usize>) -> SpiceResult<()> {
        output.clear();
        self.reverse.clear();
        while a != b {
            let left_depth = self.nodes[a].depth;
            let right_depth = self.nodes[b].depth;
            if left_depth >= right_depth {
                let (parent, edge) = self.ascend(a)?;
                output.push(edge);
                a = parent;
            }
            if right_depth >= left_depth {
                let (parent, edge) = self.ascend(b)?;
                self.reverse.push(edge);
                b = parent;
            }
        }
        output.extend(self.reverse.iter().rev().copied());
        Ok(())
    }
}

#[derive(Clone, Copy)]
struct Visit {
    node: usize,
    parent: Option<(usize, usize)>,
}

/// A single graph records both numeric and controlled voltage constraints.
/// Known edges form a spanning forest; controlled edges add structural
/// rigidity but never contribute a guessed numeric voltage. Component
/// indexes answer connectivity queries without a traversal. Numeric cycle
/// checks use rooted-forest links; controlled paths use a targeted graph walk
/// with reused scratch, clearing only previously visited vertices.
pub(super) struct ConstraintGraph<'a> {
    relations: Relations<'a>,
    known: KnownForest,
    rigid: DenseSets,
    visited: Vec<bool>,
    visits: Vec<Visit>,
    pending: Vec<usize>,
    path: Vec<usize>,
}

impl<'a> ConstraintGraph<'a> {
    fn new(unknowns: usize) -> SpiceResult<Self> {
        let vertices = unknowns
            .checked_add(1)
            .ok_or_else(|| failure("constraint vertex count overflow"))?;
        Ok(Self {
            relations: Relations::new(vertices)?,
            known: KnownForest::new(vertices)?,
            rigid: DenseSets::new(vertices)?,
            visited: vec![false; vertices],
            visits: Vec::new(),
            pending: Vec::new(),
            path: Vec::new(),
        })
    }

    pub(super) fn for_circuit(
        circuit: &'a Circuit,
        rhs: &Vector,
        inductors_short: bool,
    ) -> SpiceResult<Self> {
        use crate::devices::InitialVoltageLaw;
        let mut graph = Self::new(circuit.unknown_count())?;
        if rhs.as_slice().len() != circuit.unknown_count() {
            return Err(failure(
                "constraint source vector does not match finalized circuit",
            ));
        }
        let mut fixed = Vec::new();
        for (index, device) in circuit.devices().iter().enumerate() {
            for relation in device.initial_voltage_relations(inductors_short) {
                let [positive, negative] = relation.terminals;
                let positive = VoltageVertex::bind(circuit, positive)?;
                let negative = VoltageVertex::bind(circuit, negative)?;
                let origin = Origin::Device(device.name());
                match relation.law {
                    InitialVoltageLaw::Controlled => {
                        graph.add_controlled(positive, negative, origin)?;
                    }
                    InitialVoltageLaw::Fixed(value) => {
                        fixed.push((positive, negative, value, origin));
                    }
                    InitialVoltageLaw::Source(branch) => {
                        let rows = circuit
                            .branch_rows(index)
                            .ok_or_else(|| failure("missing initial source branch"))?;
                        if branch >= rows.len() {
                            return Err(failure("initial voltage source branch outside device"));
                        }
                        fixed.push((
                            positive,
                            negative,
                            rhs.as_slice()[rows.start + branch],
                            origin,
                        ));
                    }
                }
            }
        }
        // Preserve the established order: controlled relations first, then
        // independent relations in device order. Source loops remain for the
        // numerical solver, as before.
        for (positive, negative, value, origin) in fixed {
            graph.join(positive, negative, value, origin)?;
        }
        Ok(graph)
    }

    fn add_controlled(
        &mut self,
        positive: VoltageVertex,
        negative: VoltageVertex,
        origin: Origin<'a>,
    ) -> SpiceResult<()> {
        self.relations.add(Relation {
            positive,
            negative,
            voltage: Voltage::Controlled,
            origin,
        })?;
        self.rigid.union(positive.index(), negative.index());
        Ok(())
    }

    pub(super) fn controlled_implies(&self, a: VoltageVertex, b: VoltageVertex) -> bool {
        !self.known.equiv(a, b) && self.rigid.equiv(a.index(), b.index())
    }

    pub(super) fn join(
        &mut self,
        positive: VoltageVertex,
        negative: VoltageVertex,
        value: Real,
        origin: Origin<'a>,
    ) -> SpiceResult<Join> {
        if !value.is_finite() {
            return Err(failure(format!("nonfinite voltage relation at {origin}")));
        }
        if self.known.equiv(positive, negative) {
            // The old traversal started at the positive terminal with +0,
            // followed the unique forest path and negated the final result.
            let expected = self.difference(positive, negative)?;
            if !expected.is_finite() {
                return Err(failure(format!(
                    "nonfinite voltage cycle at {origin} (path: {})",
                    self.path_description()
                )));
            }
            return Ok(Join::Cycle { expected });
        }
        let edge = self.relations.add(Relation {
            positive,
            negative,
            voltage: Voltage::Known(value),
            origin,
        })?;
        self.rigid.union(positive.index(), negative.index());
        self.known
            .connect(&self.relations, positive.index(), negative.index(), edge);
        Ok(Join::Tree)
    }

    /// Preserve the old full DFS's exact path-order arithmetic without
    /// visiting its unrelated branches or reassociating any sum.
    fn difference(&mut self, start: VoltageVertex, target: VoltageVertex) -> SpiceResult<Real> {
        self.known
            .path(start.index(), target.index(), &mut self.path)?;
        let mut at = start.index();
        let mut potential = 0.;
        for &edge in &self.path {
            let relation = &self
                .relations
                .edges
                .get(edge)
                .ok_or_else(|| failure("missing voltage path edge"))?
                .relation;
            let Voltage::Known(value) = relation.voltage else {
                return Err(failure("non-numeric edge in known voltage path"));
            };
            let (first, second) = (relation.positive.index(), relation.negative.index());
            if at != first && at != second {
                return Err(failure("disconnected voltage path edge"));
            }
            potential = if at == relation.positive.index() {
                potential - value
            } else {
                potential + value
            };
            at = if at == first { second } else { first };
        }
        Ok(-potential)
    }

    /// Controlled relations do not have a known numeric offset. Traverse the
    /// rigid graph only to identify the relevant constraint provenance.
    pub(super) fn controlled_path(
        &mut self,
        start: VoltageVertex,
        target: VoltageVertex,
    ) -> SpiceResult<String> {
        for visit in self.visits.drain(..) {
            self.visited[visit.node] = false;
        }
        self.pending.clear();
        self.path.clear();
        self.visits.push(Visit {
            node: start.index(),
            parent: None,
        });
        self.visited[start.index()] = true;
        self.pending.push(0);
        while let Some(index) = self.pending.pop() {
            let visit = self.visits[index];
            if visit.node == target.index() {
                let mut at = index;
                while let Some((parent, edge)) = self.visits[at].parent {
                    self.path.push(edge);
                    at = parent;
                }
                self.path.reverse();
                return Ok(self.path_description());
            }
            for (neighbor, edge, _) in self.relations.incident(visit.node) {
                if self.visited[neighbor] {
                    continue;
                }
                let next = self.visits.len();
                self.visits.push(Visit {
                    node: neighbor,
                    parent: Some((index, edge)),
                });
                self.visited[neighbor] = true;
                self.pending.push(next);
                if neighbor == target.index() {
                    break;
                }
            }
        }
        Err(failure("constraint component has no connecting path"))
    }

    pub(super) fn path_description(&self) -> String {
        if self.path.is_empty() {
            "same node".to_owned()
        } else {
            self.path
                .iter()
                .map(|&edge| self.relations.edges[edge].relation.origin.to_string())
                .collect::<Vec<_>>()
                .join(" -> ")
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const fn vertex(row: usize) -> VoltageVertex {
        VoltageVertex::Node(AbsoluteRow(row))
    }

    fn known(
        graph: &mut ConstraintGraph<'_>,
        a: VoltageVertex,
        b: VoltageVertex,
        value: Real,
        name: &'static str,
    ) {
        assert!(matches!(
            graph.join(a, b, value, Origin::Device(name)).unwrap(),
            Join::Tree
        ));
    }

    fn cycle(graph: &mut ConstraintGraph<'_>, a: VoltageVertex, b: VoltageVertex) -> Real {
        match graph.join(a, b, 0., Origin::Device("redundant")).unwrap() {
            Join::Cycle { expected } => expected,
            Join::Tree => panic!("expected an existing relation"),
        }
    }

    #[test]
    fn traversal_order_preserves_reference_rounding_in_both_directions() {
        let mut graph = ConstraintGraph::new(4).unwrap();
        let [a, b, c] = [vertex(0), vertex(1), vertex(2)];
        known(&mut graph, a, b, 1e16, "v1");
        known(&mut graph, b, c, -1e16, "v2");
        known(&mut graph, c, VoltageVertex::Ground, 1., "v3");
        assert_eq!(
            cycle(&mut graph, a, VoltageVertex::Ground).to_bits(),
            1_f64.to_bits()
        );
        assert_eq!(graph.path_description(), "v1 -> v2 -> v3");
        assert_eq!(
            cycle(&mut graph, VoltageVertex::Ground, a).to_bits(),
            (-0_f64).to_bits()
        );
        assert_eq!(graph.path_description(), "v3 -> v2 -> v1");
        assert_eq!(
            cycle(&mut graph, VoltageVertex::Ground, VoltageVertex::Ground).to_bits(),
            (-0_f64).to_bits()
        );
        assert_eq!(graph.path_description(), "same node");
        assert!(!graph.controlled_implies(vertex(3), a));
    }

    /// Independent full traversal of an adjacency list reconstructed from
    /// the inserted relations, not from production incidence links.
    fn reference_adjacency(graph: &ConstraintGraph<'_>) -> Vec<Vec<(usize, Real, bool)>> {
        let vertices = graph.relations.heads.len();
        let mut adjacency = vec![Vec::new(); vertices];
        for link in &graph.relations.edges {
            let relation = link.relation;
            let Voltage::Known(value) = relation.voltage else {
                panic!("known forest only");
            };
            let (positive, negative) = (relation.positive.index(), relation.negative.index());
            adjacency[positive].push((negative, value, true));
            adjacency[negative].push((positive, value, false));
        }
        adjacency
    }

    fn reference(
        adjacency: &[Vec<(usize, Real, bool)>],
        a: VoltageVertex,
        b: VoltageVertex,
    ) -> Real {
        let vertices = adjacency.len();
        let mut potential = vec![0.; vertices];
        let mut seen = vec![false; vertices];
        seen[a.index()] = true;
        let mut stack = vec![a.index()];
        while let Some(from) = stack.pop() {
            for &(to, value, subtract) in &adjacency[from] {
                if seen[to] {
                    continue;
                }
                potential[to] = if subtract {
                    potential[from] - value
                } else {
                    potential[from] + value
                };
                seen[to] = true;
                stack.push(to);
            }
        }
        -potential[b.index()]
    }

    #[test]
    fn path_local_walk_matches_old_full_traversal_bit_for_bit() {
        let size = 63;
        for reversed in [false, true] {
            let mut graph = ConstraintGraph::new(size).unwrap();
            for step in 0..size {
                let row = if reversed { size - step - 1 } else { step };
                let parent = if row == 0 {
                    VoltageVertex::Ground
                } else {
                    vertex((row - 1) / 2)
                };
                let value = [1e16, -1e16, 1., -1., 1e-10, -1e-10][row % 6];
                if row % 2 == 0 {
                    known(&mut graph, vertex(row), parent, value, "edge");
                } else {
                    known(&mut graph, parent, vertex(row), value, "edge");
                }
            }
            let vertices: Vec<_> = std::iter::once(VoltageVertex::Ground)
                .chain((0..size).map(vertex))
                .collect();
            let adjacency = reference_adjacency(&graph);
            for &a in &vertices {
                for &b in &vertices {
                    let expected = reference(&adjacency, a, b);
                    assert_eq!(
                        cycle(&mut graph, a, b).to_bits(),
                        expected.to_bits(),
                        "{a:?} to {b:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn incidence_retains_directional_order_and_parallel_and_self_links() {
        let mut relations = Relations::new(4).unwrap();
        let a = vertex(0);
        let b = vertex(1);
        let c = vertex(2);
        for (positive, negative) in [(a, b), (b, a), (a, c), (c, a), (a, a), (a, b)] {
            relations
                .add(Relation {
                    positive,
                    negative,
                    voltage: Voltage::Controlled,
                    origin: Origin::Device("controlled"),
                })
                .unwrap();
        }
        let links: Vec<_> = relations
            .incident(a.index())
            .map(|(neighbor, edge, _)| (neighbor, edge))
            .collect();
        assert_eq!(
            links,
            [
                (b.index(), 5),
                (a.index(), 4),
                (c.index(), 2),
                (b.index(), 0),
                (c.index(), 3),
                (b.index(), 1)
            ]
        );
    }

    #[test]
    fn controlled_rigidity_reports_only_the_path_between_requested_vertices() {
        let mut graph = ConstraintGraph::new(4).unwrap();
        let [a, b, c, d] = [vertex(0), vertex(1), vertex(2), vertex(3)];
        known(&mut graph, a, VoltageVertex::Ground, 2., "v1");
        graph.add_controlled(b, a, Origin::Device("e1")).unwrap();
        graph.add_controlled(d, c, Origin::Device("e2")).unwrap();
        assert!(graph.controlled_implies(b, VoltageVertex::Ground));
        assert_eq!(
            graph.controlled_path(b, VoltageVertex::Ground).unwrap(),
            "e1 -> v1"
        );
        assert!(!graph.controlled_implies(b, d));
        assert!(!graph.controlled_implies(a, VoltageVertex::Ground));
    }

    #[test]
    #[ignore = "manual workload: large redundant voltage-constraint graph"]
    fn redundant_constraint_graph_benchmark() {
        use std::time::Instant;
        const N: usize = 10_000;
        let mut graph = ConstraintGraph::new(N).unwrap();
        for row in 0..N {
            let parent = if row == 0 {
                VoltageVertex::Ground
            } else {
                vertex((row - 1) / 2)
            };
            known(&mut graph, vertex(row), parent, 1., "edge");
        }
        // Every constraint is redundant with one adjacent forest edge.
        // The previous DFS visited N+1 vertices for each relation.
        let started = Instant::now();
        let mut visited = 0;
        for row in 1..N {
            assert_eq!(cycle(&mut graph, vertex(row), vertex((row - 1) / 2)), 1.);
            visited += graph.path.len() + 1;
        }
        let local_time = started.elapsed();
        let adjacency = reference_adjacency(&graph);
        let started = Instant::now();
        for row in 1..N {
            assert_eq!(
                reference(&adjacency, vertex(row), vertex((row - 1) / 2)),
                1.
            );
        }
        let full_time = started.elapsed();
        println!(
            "{} redundant constraints: {visited} path visits vs {} full DFS vertices; {local_time:?} vs {full_time:?}",
            N - 1,
            (N - 1) * (N + 1)
        );
        assert_eq!(visited, 2 * (N - 1));
    }
}

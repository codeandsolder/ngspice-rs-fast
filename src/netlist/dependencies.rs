//! Indexed lexical dependencies. Edges point from a declaration to the
//! declarations it needs. Node indices encode the caller's diagnostic order.
use std::collections::VecDeque;

struct Adjacency {
    offsets: Vec<usize>,
    targets: Vec<usize>,
}

impl Adjacency {
    fn from_edges(nodes: usize, edges: &[(usize, usize)]) -> Self {
        let mut offsets = vec![0; nodes + 1];
        for &(from, _) in edges {
            offsets[from + 1] += 1;
        }
        prefix_offsets(&mut offsets);
        let mut cursor = offsets[..nodes].to_vec();
        let mut targets = vec![0; edges.len()];
        for &(from, to) in edges {
            targets[cursor[from]] = to;
            cursor[from] += 1;
        }
        // Sort locally, not the entire edge set. Compact duplicate references
        // in place, updating offsets only after reading the original bounds.
        let mut write = 0;
        for node in 0..nodes {
            let (start, end) = (offsets[node], offsets[node + 1]);
            targets[start..end].sort_unstable();
            offsets[node] = write;
            let mut last = None;
            for read in start..end {
                let target = targets[read];
                if last != Some(target) {
                    targets[write] = target;
                    write += 1;
                    last = Some(target);
                }
            }
        }
        offsets[nodes] = write;
        targets.truncate(write);
        Self { offsets, targets }
    }

    fn transpose(&self) -> Self {
        let nodes = self.len();
        let mut offsets = vec![0; nodes + 1];
        for &target in &self.targets {
            offsets[target + 1] += 1;
        }
        prefix_offsets(&mut offsets);
        let mut cursor = offsets[..nodes].to_vec();
        let mut targets = vec![0; self.targets.len()];
        // Visiting sources in order also orders every transposed row.
        for source in 0..nodes {
            for &target in self.at(source) {
                targets[cursor[target]] = source;
                cursor[target] += 1;
            }
        }
        Self { offsets, targets }
    }

    fn at(&self, node: usize) -> &[usize] {
        &self.targets[self.offsets[node]..self.offsets[node + 1]]
    }

    const fn len(&self) -> usize {
        self.offsets.len() - 1
    }
}

fn prefix_offsets(offsets: &mut [usize]) {
    let mut total = 0;
    for offset in offsets {
        total += *offset;
        *offset = total;
    }
}

/// Compact immutable forward and reverse declaration dependencies. Duplicate
/// references collapse; neighbors are ordered by dense declaration index.
pub(super) struct Dependencies {
    outgoing: Adjacency,
    incoming: Adjacency,
}

impl Dependencies {
    pub(crate) fn new(nodes: usize, edges: Vec<(usize, usize)>) -> Self {
        let outgoing = Adjacency::from_edges(nodes, &edges);
        drop(edges);
        let incoming = outgoing.transpose();
        Self { outgoing, incoming }
    }

    pub(crate) fn reachable(&self, roots: impl IntoIterator<Item = usize>) -> Vec<bool> {
        let mut walk = Reachability::default();
        walk.search(
            self.outgoing.len(),
            roots,
            |node| self.outgoing.at(node),
            None,
        );
        walk.seen
    }

    /// Earliest unseen dependent at each step, for an undefined-name chain.
    pub(crate) fn dependent_chain(&self, mut node: usize) -> Vec<usize> {
        let mut seen = vec![false; self.outgoing.len()];
        seen[node] = true;
        let mut chain = Vec::new();
        while let Some(&next) = self.incoming.at(node).iter().find(|&&n| !seen[n]) {
            seen[next] = true;
            chain.push(next);
            node = next;
        }
        chain
    }

    /// Evaluate prerequisites first, breaking equal-depth ties by declaration
    /// order (`inp_sort_params`). Report a blocked index if the graph is cyclic.
    pub(crate) fn evaluation_order(&self) -> Result<Vec<usize>, usize> {
        let nodes = self.outgoing.len();
        if self.outgoing.targets.is_empty() {
            return Ok((0..nodes).collect());
        }
        let mut remaining: Vec<_> = (0..nodes).map(|n| self.outgoing.at(n).len()).collect();
        let mut level = vec![0; nodes];
        let mut order: Vec<_> = (0..nodes).filter(|&n| remaining[n] == 0).collect();
        let mut cursor = 0;
        while let Some(&node) = order.get(cursor) {
            cursor += 1;
            for &dependent in self.incoming.at(node) {
                level[dependent] = level[dependent].max(level[node] + 1);
                remaining[dependent] -= 1;
                if remaining[dependent] == 0 {
                    order.push(dependent);
                }
            }
        }
        if let Some(blocked) = remaining.iter().position(|&n| n != 0) {
            return Err(blocked);
        }
        // All remaining counts are zero. Reuse them as level-bucket cursors;
        // ascending node iteration preserves the deck tie order in O(V).
        let levels = level.iter().copied().max().map_or(0, |n| n + 1);
        remaining.truncate(levels);
        for &depth in &level {
            remaining[depth] += 1;
        }
        prefix_offsets(&mut remaining);
        remaining.rotate_right(1);
        remaining[0] = 0;
        for (node, depth) in level.into_iter().enumerate() {
            order[remaining[depth]] = node;
            remaining[depth] += 1;
        }
        Ok(order)
    }

    /// Find the earliest reachable cyclic SCC, then its shortest cycle with
    /// declaration-order ties. Both DFS passes use explicit stacks.
    pub(crate) fn cycle(&self, reachable: &[bool]) -> Option<Vec<usize>> {
        if self.outgoing.targets.is_empty() {
            return None;
        }
        let finish = self.finish_order(reachable);
        let mut assigned = vec![false; self.outgoing.len()];
        let mut stack = Vec::new();
        let mut component = Vec::new();
        let mut best = Vec::new();
        let mut best_start = None;
        for root in finish.into_iter().rev() {
            if assigned[root] {
                continue;
            }
            assigned[root] = true;
            stack.push(root);
            component.clear();
            let mut first = root;
            while let Some(node) = stack.pop() {
                component.push(node);
                first = first.min(node);
                for &next in self.incoming.at(node) {
                    if reachable[next] && !assigned[next] {
                        assigned[next] = true;
                        stack.push(next);
                    }
                }
            }
            if (component.len() > 1 || self.outgoing.at(first).contains(&first))
                && best_start.is_none_or(|earliest| first < earliest)
            {
                std::mem::swap(&mut component, &mut best);
                best_start = Some(first);
            }
        }
        let start = best_start?;
        self.shortest_cycle(&best, start)
    }

    fn finish_order(&self, reachable: &[bool]) -> Vec<usize> {
        let mut visited = vec![false; self.outgoing.len()];
        let mut stack = Vec::<(usize, usize)>::new();
        let mut order = Vec::new();
        for root in 0..reachable.len() {
            if visited[root] || !reachable[root] {
                continue;
            }
            visited[root] = true;
            stack.push((root, 0));
            while let Some((node, next_edge)) = stack.last_mut() {
                if let Some(&next) = self.outgoing.at(*node).get(*next_edge) {
                    *next_edge += 1;
                    if reachable[next] && !visited[next] {
                        visited[next] = true;
                        stack.push((next, 0));
                    }
                } else {
                    order.push(*node);
                    stack.pop();
                }
            }
        }
        order
    }

    fn shortest_cycle(&self, component: &[usize], start: usize) -> Option<Vec<usize>> {
        let mut member = vec![false; self.outgoing.len()];
        for &node in component {
            member[node] = true;
        }
        let mut parent = vec![None; member.len()];
        parent[start] = Some(start);
        let mut queue = VecDeque::from([start]);
        while let Some(node) = queue.pop_front() {
            for &next in self.outgoing.at(node) {
                if !member[next] {
                    continue;
                }
                if next == start {
                    let mut path = vec![node];
                    let mut at = node;
                    while at != start {
                        at = parent[at]?;
                        path.push(at);
                    }
                    path.reverse();
                    path.push(start);
                    return Some(path);
                }
                if parent[next].is_none() {
                    parent[next] = Some(node);
                    queue.push_back(next);
                }
            }
        }
        None
    }

    pub(crate) fn all_cycle(&self) -> Option<Vec<usize>> {
        self.cycle(&vec![true; self.outgoing.len()])
    }
}

/// Traversal scratch for incrementally linked source files. Clear only vertices
/// visited by the previous query, including on early termination.
#[derive(Default)]
pub(super) struct Reachability {
    seen: Vec<bool>,
    visited: Vec<usize>,
    pending: Vec<usize>,
}

impl Reachability {
    pub(super) fn search<'a>(
        &mut self,
        nodes: usize,
        roots: impl IntoIterator<Item = usize>,
        edges: impl Fn(usize) -> &'a [usize],
        target: Option<usize>,
    ) -> bool {
        for node in self.visited.drain(..) {
            self.seen[node] = false;
        }
        self.seen.resize(nodes, false);
        self.pending.clear();
        for root in roots {
            self.discover(root);
        }
        while let Some(node) = self.pending.pop() {
            if target == Some(node) {
                return true;
            }
            for &next in edges(node) {
                self.discover(next);
            }
        }
        false
    }

    fn discover(&mut self, node: usize) {
        if !self.seen[node] {
            self.seen[node] = true;
            self.visited.push(node);
            self.pending.push(node);
        }
    }
}

/// A definition's stable source identity. The same index can be reused
/// against a numerically literalized clone of the immutable source tree.
#[derive(Debug)]
struct Definition {
    path: Vec<usize>,
    names: Vec<String>,
    owner: Option<usize>,
    children: std::collections::BTreeMap<String, usize>,
}

/// One lexical definition index, shared by reachability, model demand,
/// occurrence expansion and prepared declarations.
#[expect(
    clippy::redundant_pub_crate,
    reason = "CLI, analysis and device expansion share this internal graph through the crate-scoped re-export"
)]
pub(crate) struct SubcircuitDependencies {
    definitions: Vec<Definition>,
    roots: std::collections::BTreeMap<String, usize>,
    root_ordinals: Vec<usize>,
    active: Vec<bool>,
    retained: Vec<bool>,
    cycle: Option<Vec<usize>>,
}

impl SubcircuitDependencies {
    pub(crate) fn new(netlist: &super::ast::Netlist) -> Self {
        let mut index = Self {
            definitions: Vec::new(),
            roots: std::collections::BTreeMap::new(),
            root_ordinals: Vec::new(),
            active: Vec::new(),
            retained: Vec::new(),
            cycle: None,
        };
        index.roots = index.index_scope(&netlist.subcircuits, None, &[], &[]);
        let mut edges = Vec::new();
        let mut source_edges = Vec::new();
        for id in 0..index.len() {
            let source = index.definition(netlist, id);
            let top = index.top_level(id);
            for target in index.targets(Some(id), &source.devices) {
                edges.push((id, target));
                source_edges.push((top, index.top_level(target)));
            }
        }
        let roots: Vec<_> = index.targets(None, &netlist.devices).collect();
        let graph = Dependencies::new(index.len(), edges);
        index.active = graph.reachable(roots.iter().copied());
        index.cycle = graph.cycle(&index.active);
        // The source pruner removes only unused top-level definitions.
        // Nested syntax within a retained definition participates in model
        // retention even when that nested body is never instantiated.
        let source = Dependencies::new(index.len(), source_edges);
        let retained_roots = source.reachable(roots);
        index.retained = (0..index.len())
            .map(|id| retained_roots[index.top_level(id)])
            .collect();
        index
    }

    fn index_scope(
        &mut self,
        definitions: &[super::ast::Subcircuit],
        owner: Option<usize>,
        path: &[usize],
        names: &[String],
    ) -> std::collections::BTreeMap<String, usize> {
        let mut children = std::collections::BTreeMap::new();
        for (ordinal, definition) in definitions.iter().enumerate() {
            let name = definition.name.to_ascii_lowercase();
            // The first declaration in each lexical scope wins. Retain
            // structural indices, never re-identify a body by a bare name.
            let id = self.definitions.len();
            if owner.is_none() {
                self.root_ordinals.push(id);
            }
            let mut path = path.to_vec();
            path.push(ordinal);
            let mut names = names.to_vec();
            names.push(name.clone());
            self.definitions.push(Definition {
                path: path.clone(),
                names: names.clone(),
                owner,
                children: std::collections::BTreeMap::new(),
            });
            children.entry(name).or_insert(id);
            let nested = self.index_scope(&definition.subcircuits, Some(id), &path, &names);
            self.definitions[id].children = nested;
        }
        children
    }

    fn top_level(&self, mut id: usize) -> usize {
        while let Some(owner) = self.owner(id) {
            id = owner;
        }
        id
    }

    pub(crate) const fn len(&self) -> usize {
        self.definitions.len()
    }

    pub(crate) fn definition<'a>(
        &self,
        netlist: &'a super::ast::Netlist,
        id: usize,
    ) -> &'a super::ast::Subcircuit {
        let mut scope = &netlist.subcircuits;
        let path = &self.definitions[id].path;
        for &ordinal in &path[..path.len() - 1] {
            scope = &scope[ordinal].subcircuits;
        }
        &scope[path[path.len() - 1]]
    }

    pub(crate) fn names(&self, id: usize) -> &[String] {
        &self.definitions[id].names
    }

    pub(crate) fn device_scopes<'a>(
        &'a self,
        netlist: &'a super::ast::Netlist,
    ) -> impl Iterator<Item = (&'a [String], &'a [super::ast::DeviceInstance])> + 'a {
        std::iter::once((&[][..], netlist.devices.as_slice())).chain((0..self.len()).map(
            move |id| {
                (
                    self.names(id),
                    self.definition(netlist, id).devices.as_slice(),
                )
            },
        ))
    }

    pub(crate) fn owner(&self, id: usize) -> Option<usize> {
        self.definitions[id].owner
    }

    pub(crate) fn resolve(&self, mut scope: Option<usize>, name: &str) -> Option<usize> {
        let name = crate::primitives::ascii::folded(name);
        while let Some(id) = scope {
            if let Some(&target) = self.definitions[id].children.get(name.as_ref()) {
                return Some(target);
            }
            scope = self.owner(id);
        }
        self.roots.get(name.as_ref()).copied()
    }

    fn targets<'a>(
        &'a self,
        scope: Option<usize>,
        devices: &'a [super::ast::DeviceInstance],
    ) -> impl Iterator<Item = usize> + 'a {
        devices
            .iter()
            .filter(|device| device.designator == 'x')
            .filter_map(|device| device.model.as_deref())
            .filter_map(move |name| self.resolve(scope, name))
    }

    pub(crate) fn active(&self) -> impl Iterator<Item = usize> + '_ {
        self.active
            .iter()
            .enumerate()
            .filter_map(|(id, active)| active.then_some(id))
    }

    pub(crate) fn retained(&self) -> impl Iterator<Item = usize> + '_ {
        self.retained
            .iter()
            .enumerate()
            .filter_map(|(id, retained)| retained.then_some(id))
    }

    pub(crate) fn root_retained(&self, ordinal: usize) -> bool {
        self.root_ordinals
            .get(ordinal)
            .is_some_and(|&id| self.retained[id])
    }

    pub(crate) fn cycle(&self) -> Option<&[usize]> {
        self.cycle.as_deref()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dependency_order_and_cycles_are_deterministic() {
        let dag = Dependencies::new(6, vec![(3, 0), (3, 0), (2, 1), (5, 3), (3, 1)]);
        assert_eq!(dag.evaluation_order(), Ok(vec![0, 1, 4, 2, 3, 5]));
        assert_eq!(dag.dependent_chain(1), vec![2]);
        assert_eq!(dag.all_cycle(), None);
        let cyclic = Dependencies::new(
            7,
            vec![
                (0, 1),
                (1, 3),
                (3, 1),
                (1, 2),
                (2, 1),
                (4, 4),
                (5, 6),
                (6, 5),
            ],
        );
        assert_eq!(cyclic.all_cycle(), Some(vec![1, 2, 1]));
        assert_eq!(cyclic.cycle(&cyclic.reachable([4, 5])), Some(vec![4, 4]));
        assert_eq!(cyclic.cycle(&cyclic.reachable([])), None);
        assert!(cyclic.evaluation_order().is_err());
    }

    // Enumerate simple paths independently of SCC or breadth-first traversal.
    fn reference_cycles(
        edges: &[[bool; 3]; 3],
        active: &[bool],
        path: &mut Vec<usize>,
        best: &mut Option<Vec<usize>>,
    ) {
        let first = path[0];
        let last = *path.last().unwrap();
        for (next, &edge) in edges[last].iter().enumerate() {
            if !edge || !active[next] {
                continue;
            }
            if next == first {
                path.push(next);
                if best
                    .as_ref()
                    .is_none_or(|old| (path.len(), &*path) < (old.len(), old))
                {
                    *best = Some(path.clone());
                }
                path.pop();
            } else if !path.contains(&next) {
                path.push(next);
                reference_cycles(edges, active, path, best);
                path.pop();
            }
        }
    }

    fn reference_order(edges: &[[bool; 3]; 3]) -> Option<Vec<usize>> {
        let mut order = Vec::new();
        let mut done = [false; 3];
        for _ in 0..3 {
            let level: Vec<_> = (0..3)
                .filter(|&node| {
                    !done[node]
                        && edges[node]
                            .iter()
                            .enumerate()
                            .all(|(other, &edge)| !edge || done[other])
                })
                .collect();
            for node in level {
                done[node] = true;
                order.push(node);
            }
        }
        (order.len() == 3).then_some(order)
    }

    #[test]
    fn exhaustive_three_vertex_dependencies_match_independent_paths_and_levels() {
        for bits in 0..512_u16 {
            let edges =
                std::array::from_fn(|a| std::array::from_fn(|b| bits & (1 << (3 * a + b)) != 0));
            let mut list = Vec::new();
            for (a, row) in edges.iter().enumerate().rev() {
                for (b, &edge) in row.iter().enumerate().rev() {
                    if edge {
                        list.extend([(a, b), (a, b)]);
                    }
                }
            }
            let graph = Dependencies::new(3, list);
            assert_eq!(
                graph.evaluation_order().ok(),
                reference_order(&edges),
                "{bits}"
            );
            for roots in 0..8_u8 {
                let mut active = std::array::from_fn::<_, 3, _>(|a| roots & (1 << a) != 0);
                for _ in 0..3 {
                    for (a, row) in edges.iter().enumerate() {
                        if active[a] {
                            for (b, &edge) in row.iter().enumerate() {
                                active[b] |= edge;
                            }
                        }
                    }
                }
                assert_eq!(
                    graph.reachable((0..3).filter(|a| roots & (1 << a) != 0)),
                    active
                );
                let expected = (0..3).filter(|&a| active[a]).find_map(|start| {
                    let mut best = None;
                    reference_cycles(&edges, &active, &mut vec![start], &mut best);
                    best
                });
                assert_eq!(graph.cycle(&active), expected, "{bits}, roots={roots}");
            }
        }
    }

    #[test]
    fn long_chains_and_cycles_do_not_use_the_call_stack() {
        let n = 50_000;
        let mut edges: Vec<_> = (1..n).map(|i| (i - 1, i)).collect();
        let dag = Dependencies::new(n, edges.clone());
        assert_eq!(
            dag.evaluation_order().unwrap(),
            (0..n).rev().collect::<Vec<_>>()
        );
        assert_eq!(dag.all_cycle(), None);
        edges.push((n - 1, 0));
        let cycle = Dependencies::new(n, edges).all_cycle().unwrap();
        assert_eq!(cycle.len(), n + 1);
        assert!(cycle[..n].iter().copied().eq(0..n));
        assert_eq!(cycle[n], 0);
    }

    #[test]
    fn incremental_reachability_resets_even_after_early_exit() {
        let mut scratch = Reachability::default();
        let mut edges = [vec![1, 2], vec![], vec![3], vec![]];
        assert!(scratch.search(4, [0], |n| &edges[n], Some(2)));
        assert!(!scratch.search(4, [1], |n| &edges[n], Some(3)));
        edges[1].push(3);
        assert!(scratch.search(4, [1], |n| &edges[n], Some(3)));
        assert!(scratch.search(4, [3], |n| &edges[n], Some(3)));
        assert!(!scratch.search(4, [3], |n| &edges[n], Some(0)));
    }
}

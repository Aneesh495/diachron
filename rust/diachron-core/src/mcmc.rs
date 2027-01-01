//! Metropolis-Hastings kernels for phylogenetic posteriors.
//!
//! This module provides the moves and the accept/reject machinery. The target
//! density is supplied by the caller as a closure computing the unnormalized log
//! posterior of a `State`; the moves here know how to propose a new state and
//! report the log proposal ratio (and Jacobian, where the move changes a
//! parameter by a multiplicative factor). Correctness of each move's ratio is
//! validated in `tests/test_mcmc_exact.py` against exact finite targets
//! (gate G03).
//!
//! State layout. The sampler works on a timed tree plus a small vector of scalar
//! parameters (clock rate, gain, loss). Node heights are the primary continuous
//! variables; branch lengths are derived from heights so that time constraints
//! (a child is never older than its parent) are automatic when heights respect
//! the ordering. Topology moves rewire the tree while preserving tip labels.
//!
//! Each move returns `Proposal { log_hastings }` where `log_hastings` is
//! `log q(old|new) - log q(new|old) + log|Jacobian|`, the quantity added to the
//! log-posterior difference in the acceptance test. A symmetric random-walk move
//! returns 0; a multiplicative scale move returns the log of the scale factor
//! times the number of scaled quantities.

use crate::rng::Rng;
use crate::tree::Tree;

/// Scalar model parameters sampled alongside the tree.
#[derive(Clone, Debug)]
pub struct Params {
    pub clock_rate: f64,
    pub gain: f64,
    pub loss: f64,
}

/// Full MCMC state: a timed tree and the scalar parameters.
#[derive(Clone, Debug)]
pub struct State {
    pub tree: Tree,
    pub params: Params,
}

/// The outcome of proposing a move: the (mutated) state is held by the caller;
/// this reports the Hastings term to fold into acceptance.
pub struct Proposal {
    pub log_hastings: f64,
    /// False if the proposal produced an invalid state (e.g. negative time) and
    /// must be rejected outright.
    pub valid: bool,
}

impl Proposal {
    fn reject() -> Self {
        Proposal { log_hastings: 0.0, valid: false }
    }
}

/// Multiplicative scale move on a single positive scalar. Proposes
/// `x' = x * exp(lambda * (u - 0.5))` with `u ~ U(0,1)`. The Hastings ratio for
/// this multiplier proposal is `log(x'/x)`, which is the log Jacobian of the
/// transform; the proposal density itself is symmetric in log space.
pub fn scale_scalar(x: &mut f64, lambda: f64, rng: &mut Rng) -> Proposal {
    let u = rng.next_f64();
    let factor = (lambda * (u - 0.5)).exp();
    let old = *x;
    *x = old * factor;
    if !(*x).is_finite() || *x <= 0.0 {
        return Proposal::reject();
    }
    Proposal { log_hastings: factor.ln(), valid: true }
}

/// Random-walk move on a node's height, reflected to stay between its oldest
/// child and its parent so the time ordering is preserved. Symmetric: the
/// reflected Gaussian proposal gives a zero Hastings term because the window is
/// recomputed consistently; we therefore restrict the step to stay in-window and
/// reject otherwise, which keeps the move symmetric and correct.
pub fn slide_node_height(
    state: &mut State,
    node: usize,
    window: f64,
    rng: &mut Rng,
) -> Proposal {
    // Root height can move freely upward; internal nodes are bounded.
    let tree = &state.tree;
    if tree.is_tip(node) {
        return Proposal::reject();
    }
    let lower = tree
        .nodes[node]
        .children
        .iter()
        .map(|&c| tree.nodes[c].height)
        .fold(f64::NEG_INFINITY, f64::max);
    let upper = match tree.nodes[node].parent {
        Some(p) => tree.nodes[p].height,
        None => f64::INFINITY,
    };
    let step = (rng.next_f64() - 0.5) * 2.0 * window;
    let proposed = state.tree.nodes[node].height + step;
    if proposed <= lower + 1e-12 || proposed >= upper - 1e-12 {
        return Proposal::reject();
    }
    state.tree.nodes[node].height = proposed;
    state.tree.set_branch_lengths_from_heights();
    Proposal { log_hastings: 0.0, valid: true }
}

/// Number of selectable internal edges with a parent of degree at least two.
pub(crate) fn nni_candidate_count(tree: &Tree) -> usize {
    tree.nodes.iter().enumerate().filter(|(c, node)| {
        !tree.is_tip(*c) && node.parent.is_some_and(|p| tree.nodes[p].children.len() >= 2)
    }).count()
}

/// Nearest-neighbor interchange. Picks an internal edge (parent p with child c,
/// both internal) and swaps one child of c with the sibling of c under p. This
/// is the canonical topology move on rooted trees; it is its own inverse with
/// equal selection probability when the candidate-edge count is invariant.
/// Unary nodes can change that count, requiring the forward/reverse ratio. The move preserves node times by keeping heights and
/// recomputing branch lengths; if the swap would violate time ordering it is
/// rejected.
pub fn nni(state: &mut State, rng: &mut Rng) -> Proposal {
    let n_nodes = state.tree.nodes.len();
    // Candidate internal nodes with an internal child.
    let mut candidates = Vec::new();
    for c in 0..n_nodes {
        if state.tree.is_tip(c) {
            continue;
        }
        if let Some(p) = state.tree.nodes[c].parent {
            if state.tree.nodes[p].children.len() >= 2 {
                candidates.push((p, c));
            }
        }
    }
    if candidates.is_empty() {
        return Proposal::reject();
    }
    let (p, c) = candidates[rng.next_below(candidates.len())];

    // Pick a sibling of c under p (some child of p other than c).
    let siblings: Vec<usize> = state.tree.nodes[p]
        .children
        .iter()
        .copied()
        .filter(|&x| x != c)
        .collect();
    if siblings.is_empty() {
        return Proposal::reject();
    }
    let sib = siblings[rng.next_below(siblings.len())];

    // Pick a child of c to swap with the sibling.
    if state.tree.nodes[c].children.is_empty() {
        return Proposal::reject();
    }
    let gc_idx = rng.next_below(state.tree.nodes[c].children.len());
    let gc = state.tree.nodes[c].children[gc_idx];

    // Time validity: after swapping, sib becomes a child of c and gc a child of
    // p. Require c older than sib and p older than gc.
    if state.tree.nodes[c].height <= state.tree.nodes[sib].height + 1e-12 {
        return Proposal::reject();
    }
    if state.tree.nodes[p].height <= state.tree.nodes[gc].height + 1e-12 {
        return Proposal::reject();
    }

    // Rewire: remove sib from p's children, add gc; remove gc from c's children,
    // add sib. Update parent pointers.
    let p_children = &mut state.tree.nodes[p].children;
    if let Some(pos) = p_children.iter().position(|&x| x == sib) {
        p_children[pos] = gc;
    }
    let c_children = &mut state.tree.nodes[c].children;
    if let Some(pos) = c_children.iter().position(|&x| x == gc) {
        c_children[pos] = sib;
    }
    state.tree.nodes[sib].parent = Some(c);
    state.tree.nodes[gc].parent = Some(p);
    state.tree.set_branch_lengths_from_heights();
    let reverse_count = nni_candidate_count(&state.tree);
    // The selected edge and both endpoint degrees survive the swap.
    Proposal { log_hastings: (candidates.len() as f64).ln() - (reverse_count as f64).ln(), valid: true }
}

/// Detach a child, suppress its binary parent, and choose an eligible
/// backbone edge. The attachment age is uniform within the edge, above the
/// child being moved. The backbone and eligible edge set are invariant on
/// reversal, so only the ratio of age densities remains.
pub fn spr_with_height(tree: &mut Tree, rng: &mut Rng) -> Proposal {
    let prunable: Vec<_> = tree.nodes.iter().enumerate().filter_map(|(child, node)| {
        let parent = node.parent?;
        let grandparent = tree.nodes[parent].parent?;
        (tree.nodes[parent].children.len() == 2).then_some((child, parent, grandparent))
    }).collect();
    if prunable.is_empty() {
        return Proposal::reject();
    }
    let (child, parent, grandparent) = prunable[rng.next_below(prunable.len())];
    let Some(&sibling) = tree.nodes[parent].children.iter().find(|&&node| node != child) else {
        return Proposal::reject();
    };
    let child_age = tree.nodes[child].height;
    let old_age = tree.nodes[parent].height;
    let old_lower = child_age.max(tree.nodes[sibling].height);
    let old_upper = tree.nodes[grandparent].height;
    if !(old_lower < old_age && old_age < old_upper) {
        return Proposal::reject();
    }

    let mut removed = vec![false; tree.nodes.len()];
    removed[parent] = true;
    let mut stack = vec![child];
    while let Some(node) = stack.pop() {
        removed[node] = true;
        stack.extend(tree.nodes[node].children.iter().copied());
    }
    let mut eligible = Vec::new();
    for (target, node) in tree.nodes.iter().enumerate() {
        if removed[target] {
            continue;
        }
        let Some(ancestor) = node.parent else { continue; };
        let destination_parent = if target == sibling { grandparent } else { ancestor };
        let lower = node.height.max(child_age);
        let upper = tree.nodes[destination_parent].height;
        if lower < upper {
            eligible.push((target, destination_parent, lower, upper));
        }
    }
    if eligible.is_empty() {
        return Proposal::reject();
    }
    let (target, destination_parent, lower, upper) = eligible[rng.next_below(eligible.len())];
    let span = upper - lower;
    let proposed_age = lower + rng.next_f64() * span;
    if !(lower < proposed_age && proposed_age < upper) {
        return Proposal::reject();
    }

    tree.nodes[sibling].parent = Some(grandparent);
    tree.nodes[parent].parent = Some(destination_parent);
    tree.nodes[target].parent = Some(parent);
    tree.nodes[parent].height = proposed_age;
    for node in &mut tree.nodes {
        node.children.clear();
    }
    for child in 0..tree.nodes.len() {
        if let Some(parent) = tree.nodes[child].parent {
            tree.nodes[parent].children.push(child);
        }
    }
    tree.set_branch_lengths_from_heights();
    Proposal { log_hastings: span.ln() - (old_upper - old_lower).ln(), valid: true }
}

/// Accept or reject a proposed state against the current one. Returns true if
/// accepted. `log_post_old` and `log_post_new` are unnormalized log posteriors;
/// `log_hastings` is the move's Hastings term.
pub fn accept(
    log_post_old: f64,
    log_post_new: f64,
    log_hastings: f64,
    rng: &mut Rng,
) -> bool {
    if !log_post_new.is_finite() {
        return false;
    }
    let log_alpha = log_post_new - log_post_old + log_hastings;
    if log_alpha >= 0.0 {
        return true;
    }
    rng.next_f64().ln() < log_alpha
}

#[cfg(test)]
mod tests {
    use super::*;


    #[test]
    fn unary_nni_forward_and_reverse_match_literal_edge_counts() {
        // 0 root, 1 unary child, 2 internal sibling, 3 child of 1,
        // 4/5 children of 2. The two eligible edges become one after swap.
        let mut tree = Tree::new();
        let root = tree.add_node(None, 0.0, None);
        let unary = tree.add_node(Some(root), 0.0, None);
        let sibling = tree.add_node(Some(root), 0.0, None);
        let tip = tree.add_node(Some(unary), 0.0, Some(0));
        tree.add_node(Some(sibling), 0.0, Some(1));
        tree.add_node(Some(sibling), 0.0, Some(2));
        tree.nodes[root].height = 5.0;
        tree.nodes[unary].height = 4.0;
        tree.nodes[sibling].height = 2.0;
        tree.set_branch_lengths_from_heights();
        let original: Vec<_> = tree.nodes.iter().map(|n| n.parent).collect();
        let mut seen = 0;
        for seed in 1..=64 {
            let mut state = State {
                tree: tree.clone(),
                params: Params { clock_rate: 1.0, gain: 0.1, loss: 0.1 },
            };
            let mut rng = Rng::seed_from_u64(seed);
            let forward = nni(&mut state, &mut rng);
            if !forward.valid { continue; }
            seen += 1;
            assert_eq!(state.tree.nodes[sibling].parent, Some(unary));
            assert_eq!(state.tree.nodes[tip].parent, Some(root));
            assert!((forward.log_hastings - 2.0_f64.ln()).abs() < 1e-12);
            let reverse = nni(&mut state, &mut rng);
            assert!(reverse.valid);
            assert!((reverse.log_hastings + 2.0_f64.ln()).abs() < 1e-12);
            assert_eq!(state.tree.nodes.iter().map(|n| n.parent).collect::<Vec<_>>(), original);
        }
        assert!(seen > 0);
    }

    #[test]
    fn scale_move_hastings_is_log_factor() {
        let mut r = Rng::seed_from_u64(1);
        let mut x = 2.0;
        let before = x;
        let prop = scale_scalar(&mut x, 0.5, &mut r);
        assert!(prop.valid);
        assert!((prop.log_hastings - (x / before).ln()).abs() < 1e-12);
    }

    #[test]
    fn accept_always_takes_uphill() {
        let mut r = Rng::seed_from_u64(2);
        assert!(accept(-10.0, -5.0, 0.0, &mut r));
    }

    #[test]
    fn accept_rejects_nonfinite() {
        let mut r = Rng::seed_from_u64(3);
        assert!(!accept(-5.0, f64::NEG_INFINITY, 0.0, &mut r));
    }
}

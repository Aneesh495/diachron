//! Native Rust MCMC chain over a timed tree and binary gain/loss parameters.
//!
//! The Python layer drives the research workflow, but the inner sampling loop is
//! available natively here so a chain can run without crossing the language
//! boundary on every step. The chain samples the tree topology and node times
//! together with the gain and loss rates against a target that is the character
//! pruning likelihood plus a coalescent tree prior plus exponential rate priors.
//! It uses the same serializable RNG as the Python driver, so a native chain is
//! equally reproducible and checkpointable.
//!
//! This module is intentionally self-contained: it owns its tree copy, applies
//! moves in place with revert-on-reject, and exposes thinned scalar draws. It is
//! validated against the pruning oracle (the likelihood it maximizes is the same
//! one the enumerator checks) and against the Python chain's behavior on shared
//! seeds for the scalar moves.

use crate::pruning::log_likelihood_block;
use crate::rng::Rng;
use crate::subst::{BinaryGainLoss, SubstModel};
use crate::tree::Tree;

/// Target density pieces and data needed to score a state.
pub struct Target {
    /// Character columns in taxon order; negative entries are missing.
    pub columns: Vec<Vec<Option<usize>>>,
    /// Coalescent effective scale (years), for the tree prior.
    pub pop_size: f64,
}

/// One native chain.
pub struct NativeChain {
    pub tree: Tree,
    pub gain: f64,
    pub loss: f64,
    pub rng: Rng,
    target: Target,
    log_post: f64,
    scale_lambda: f64,
    time_window_frac: f64,
    accepts: u64,
    proposals: u64,
    pub draws: Vec<ScalarDraw>,
}

#[derive(Clone, Debug)]
pub struct ScalarDraw {
    pub iteration: u64,
    pub log_post: f64,
    pub root_age: f64,
    pub gain: f64,
    pub loss: f64,
}

impl NativeChain {
    pub fn new(tree: Tree, gain: f64, loss: f64, seed: u64, target: Target) -> Self {
        let mut chain = NativeChain {
            tree,
            gain,
            loss,
            rng: Rng::seed_from_u64(seed),
            target,
            log_post: f64::NEG_INFINITY,
            scale_lambda: 0.5,
            time_window_frac: 0.1,
            accepts: 0,
            proposals: 0,
            draws: Vec::new(),
        };
        chain.log_post = chain.evaluate();
        chain
    }

    /// Unnormalized log posterior of the current state.
    fn evaluate(&self) -> f64 {
        if !self.gain.is_finite() || self.gain <= 0.0 || !self.loss.is_finite() || self.loss <= 0.0 {
            return f64::NEG_INFINITY;
        }
        if !self.tree.times_valid() || self.tree.nodes.iter().any(|node| {
            !node.height.is_finite() || node.height < 0.0 ||
            !node.branch_len.is_finite() || node.branch_len < 0.0
        }) {
            return f64::NEG_INFINITY;
        }
        let model = BinaryGainLoss::new(self.gain, self.loss);
        let prior = model.stationary();
        let ll = log_likelihood_block(&self.tree, &model, &self.target.columns, &prior);
        if !ll.is_finite() {
            return f64::NEG_INFINITY;
        }
        let posterior = ll + self.coalescent_log_prior() + self.rate_log_prior();
        if posterior.is_finite() { posterior } else { f64::NEG_INFINITY }
    }

    fn rate_log_prior(&self) -> f64 {
        // Exponential(mean 1e-3) on each rate.
        let rate: f64 = 1.0 / 1e-3;
        rate.ln() - rate * self.gain + rate.ln() - rate * self.loss
    }

    fn coalescent_log_prior(&self) -> f64 {
        // Condition on tip sampling times and the labelled tree topology.
        // Pair choice is part of the state: each specified pair has hazard 1/N;
        // only the survival term uses the total pair hazard choose(k,2)/N.
        let pop = self.target.pop_size;
        if !pop.is_finite() || pop <= 0.0 {
            return f64::NEG_INFINITY;
        }
        let mut events = Vec::with_capacity(self.tree.nodes.len());
        for node in &self.tree.nodes {
            if !node.height.is_finite() || node.height < 0.0 {
                return f64::NEG_INFINITY;
            }
            match node.children.len() {
                0 => events.push((node.height, false)),
                1 => (), // a unary internal vertex is not a pair merger
                2 => events.push((node.height, true)),
                _ => return f64::NEG_INFINITY,
            }
        }
        // At an equal age all samples enter before any pair merges.
        events.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap().then(a.1.cmp(&b.1)));
        let mut lp = 0.0;
        let mut lineages: i64 = 0;
        let mut prev_t = 0.0;
        for (t, is_coal) in events {
            let dt = t - prev_t;
            if lineages >= 2 && dt > 0.0 {
                let pairs = (lineages * (lineages - 1)) as f64 * 0.5;
                lp -= pairs * (dt / pop);
            }
            if is_coal {
                if lineages < 2 { return f64::NEG_INFINITY; }
                lp -= pop.ln();
                lineages -= 1;
            } else {
                lineages += 1;
            }
            prev_t = t;
        }
        if lineages == 1 { lp } else { f64::NEG_INFINITY }
    }

    fn accept(&mut self, log_post_new: f64, log_hastings: f64) -> bool {
        if !log_post_new.is_finite() {
            return false;
        }
        let log_alpha = log_post_new - self.log_post + log_hastings;
        if log_alpha >= 0.0 {
            return true;
        }
        self.rng.next_f64().max(1e-300).ln() < log_alpha
    }

    /// One Metropolis-within-Gibbs step.
    pub fn step(&mut self) {
        let kind = self.rng.next_below(5);
        self.proposals += 1;
        let mut accepted = false;
        match kind {
            0 => {
                // scale gain
                let u = self.rng.next_f64();
                let factor = (self.scale_lambda * (u - 0.5)).exp();
                let old = self.gain;
                self.gain *= factor;
                let lp = self.evaluate();
                if self.gain > 0.0 && self.accept(lp, factor.ln()) {
                    self.log_post = lp;
                    accepted = true;
                } else {
                    self.gain = old;
                }
            }
            1 => {
                // scale loss
                let u = self.rng.next_f64();
                let factor = (self.scale_lambda * (u - 0.5)).exp();
                let old = self.loss;
                self.loss *= factor;
                let lp = self.evaluate();
                if self.loss > 0.0 && self.accept(lp, factor.ln()) {
                    self.log_post = lp;
                    accepted = true;
                } else {
                    self.loss = old;
                }
            }
            2 => accepted = self.slide_internal_node(),
            3 => accepted = self.scale_root(),
            _ => accepted = self.nni(),
        }
        if accepted {
            self.accepts += 1;
        }
    }

    fn internal_nodes(&self) -> Vec<usize> {
        (0..self.tree.nodes.len())
            .filter(|&i| !self.tree.is_tip(i))
            .collect()
    }

    fn slide_internal_node(&mut self) -> bool {
        let internals = self.internal_nodes();
        if internals.is_empty() {
            return false;
        }
        let node = internals[self.rng.next_below(internals.len())];
        let lower = self.tree.nodes[node]
            .children
            .iter()
            .map(|&c| self.tree.nodes[c].height)
            .fold(f64::NEG_INFINITY, f64::max);
        let upper = match self.tree.nodes[node].parent {
            Some(p) => self.tree.nodes[p].height,
            None => f64::INFINITY,
        };
        let window = self.time_window_frac * self.tree.nodes[self.tree.root].height.max(1.0);
        if !window.is_finite() || window <= 0.0 {
            return false;
        }
        let step = (self.rng.next_f64() - 0.5) * 2.0 * window;
        let old = self.tree.nodes[node].height;
        let proposed = old + step;
        if !proposed.is_finite() || proposed <= lower + 1e-9 ||
            (upper.is_finite() && proposed >= upper - 1e-9) {
            return false;
        }
        // Non-root slides leave the root-scaled proposal width unchanged.
        // A root slide changes that width. Without reverse support the
        // Hastings ratio is zero; otherwise uniform proposal densities
        // have ratio forward_width / reverse_width.
        let mut log_hastings = 0.0;
        if node == self.tree.root {
            let reverse_window = self.time_window_frac * proposed.max(1.0);
            if !reverse_window.is_finite() || reverse_window <= 0.0 ||
                (proposed - old).abs() > reverse_window {
                return false;
            }
            log_hastings = window.ln() - reverse_window.ln();
        }
        self.tree.nodes[node].height = proposed;
        self.tree.set_branch_lengths_from_heights();
        let lp = self.evaluate();
        if self.accept(lp, log_hastings) {
            self.log_post = lp;
            true
        } else {
            self.tree.nodes[node].height = old;
            self.tree.set_branch_lengths_from_heights();
            false
        }
    }

    fn scale_root(&mut self) -> bool {
        let internals = self.internal_nodes();
        let u = self.rng.next_f64();
        let factor = (self.scale_lambda * (u - 0.5)).exp();
        let saved: Vec<f64> = internals.iter().map(|&i| self.tree.nodes[i].height).collect();
        for &i in &internals {
            self.tree.nodes[i].height *= factor;
        }
        self.tree.set_branch_lengths_from_heights();
        if !self.tree.times_valid() {
            for (k, &i) in internals.iter().enumerate() {
                self.tree.nodes[i].height = saved[k];
            }
            self.tree.set_branch_lengths_from_heights();
            return false;
        }
        let lp = self.evaluate();
        if self.accept(lp, internals.len() as f64 * factor.ln()) {
            self.log_post = lp;
            true
        } else {
            for (k, &i) in internals.iter().enumerate() {
                self.tree.nodes[i].height = saved[k];
            }
            self.tree.set_branch_lengths_from_heights();
            false
        }
    }

    fn nni(&mut self) -> bool {
        // Collect (parent, internal-child) candidates.
        let n = self.tree.nodes.len();
        let mut candidates = Vec::new();
        for c in 0..n {
            if self.tree.is_tip(c) {
                continue;
            }
            if let Some(p) = self.tree.nodes[c].parent {
                if self.tree.nodes[p].children.len() >= 2 {
                    candidates.push((p, c));
                }
            }
        }
        if candidates.is_empty() {
            return false;
        }
        let (p, c) = candidates[self.rng.next_below(candidates.len())];
        let siblings: Vec<usize> = self.tree.nodes[p]
            .children
            .iter()
            .copied()
            .filter(|&x| x != c)
            .collect();
        if siblings.is_empty() {
            return false;
        }
        let sib = siblings[self.rng.next_below(siblings.len())];
        if self.tree.nodes[c].children.is_empty() {
            return false;
        }
        let gc = self.tree.nodes[c].children[self.rng.next_below(self.tree.nodes[c].children.len())];
        if self.tree.nodes[c].height <= self.tree.nodes[sib].height + 1e-9 {
            return false;
        }
        if self.tree.nodes[p].height <= self.tree.nodes[gc].height + 1e-9 {
            return false;
        }

        // Apply swap.
        self.apply_nni(p, c, sib, gc);
        let reverse_count = crate::mcmc::nni_candidate_count(&self.tree);
        let log_hastings = (candidates.len() as f64).ln() - (reverse_count as f64).ln();
        let lp = self.evaluate();
        if self.accept(lp, log_hastings) {
            self.log_post = lp;
            true
        } else {
            // Inverse swap restores the tree.
            self.apply_nni(p, c, gc, sib);
            false
        }
    }

    fn apply_nni(&mut self, p: usize, c: usize, sib: usize, gc: usize) {
        if let Some(pos) = self.tree.nodes[p].children.iter().position(|&x| x == sib) {
            self.tree.nodes[p].children[pos] = gc;
        }
        if let Some(pos) = self.tree.nodes[c].children.iter().position(|&x| x == gc) {
            self.tree.nodes[c].children[pos] = sib;
        }
        self.tree.nodes[sib].parent = Some(c);
        self.tree.nodes[gc].parent = Some(p);
        self.tree.set_branch_lengths_from_heights();
    }

    /// Run warmup (with adaptation) then sampling, recording thinned draws.
    pub fn run(&mut self, warmup: u64, iterations: u64, thin: u64) {
        self.run_checked(warmup, iterations, thin).expect("invalid native chain run");
    }

    /// A checked entrypoint for callers that must not emit invalid draws.
    pub fn run_checked(&mut self, warmup: u64, iterations: u64, thin: u64) -> Result<(), &'static str> {
        if thin == 0 { return Err("native chain thinning must be positive"); }
        let total = warmup.checked_add(iterations).ok_or("native chain iteration count overflows")?;
        if !self.log_post.is_finite() { return Err("native chain initial posterior is not finite"); }
        for it in 0..total {
            self.step();
            if it < warmup && self.proposals % 100 == 0 {
                self.adapt();
            }
            if it >= warmup && (it - warmup) % thin == 0 {
                self.draws.push(ScalarDraw {
                    iteration: it,
                    log_post: self.log_post,
                    root_age: self.tree.nodes[self.tree.root].height,
                    gain: self.gain,
                    loss: self.loss,
                });
            }
        }
        Ok(())
    }

    fn adapt(&mut self) {
        let rate = self.accepts as f64 / self.proposals.max(1) as f64;
        let lr = 0.5 / (1.0 + self.proposals as f64 / 1000.0);
        let adjust = (lr * (rate - 0.3)).exp();
        self.scale_lambda = (self.scale_lambda * adjust).clamp(1e-3, 5.0);
        self.time_window_frac = (self.time_window_frac * adjust).clamp(1e-4, 0.9);
    }

    pub fn acceptance_rate(&self) -> f64 {
        self.accepts as f64 / self.proposals.max(1) as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tree::Tree;

    fn star_tree(n_tips: usize, root_age: f64) -> Tree {
        // A simple caterpillar so there is topology to explore.
        let mut tree = Tree::new();
        let root = tree.add_node(None, 0.0, None);
        tree.nodes[root].height = root_age;
        let mut current = root;
        let mut age = root_age;
        for t in 0..n_tips.saturating_sub(1) {
            age *= 0.7;
            let internal = tree.add_node(Some(current), 0.0, None);
            tree.nodes[internal].height = age;
            tree.add_node(Some(current), 0.0, Some(t));
            current = internal;
        }
        tree.nodes[current].taxon = Some(n_tips - 1);
        tree.root = root;
        tree.set_branch_lengths_from_heights();
        tree
    }

    #[test]
    fn native_chain_runs_and_mixes() {
        let n = 6;
        let tree = star_tree(n, 5000.0);
        // Two informative characters.
        let columns = vec![
            (0..n).map(|i| Some((i % 2) as usize)).collect::<Vec<_>>(),
            (0..n).map(|i| Some(((i / 2) % 2) as usize)).collect::<Vec<_>>(),
        ];
        let target = Target { columns, pop_size: 3000.0 };
        let mut chain = NativeChain::new(tree, 5e-4, 1e-3, 42, target);
        chain.run(500, 1500, 10);
        assert!(!chain.draws.is_empty());
        assert!(chain.acceptance_rate() > 0.0 && chain.acceptance_rate() < 1.0);
        // Log posterior should be finite throughout the retained draws.
        assert!(chain.draws.iter().all(|d| d.log_post.is_finite()));
    }

    #[test]
    fn native_root_slide_respects_reverse_window_and_hastings_ratio() {
        // With no observed characters and two contemporaneous tips, the
        // root-age target is proportional to exp(-height / pop_size).
        // Enumerate deterministic RNG witnesses using literal forward and
        // reverse uniform densities, independently of the production move.
        let mut mismatches = 0;
        let mut reverse_impossible = 0;
        let mut reversible_up = 0;
        let mut reversible_down = 0;
        for height in [2.0_f64, 10.0, 100.0] {
            for frac in [0.1_f64, 0.9] {
                for seed in 1..=64 {
                    let mut tree = Tree::new();
                    let root = tree.add_node(None, 0.0, None);
                    tree.nodes[root].height = height;
                    tree.add_node(Some(root), height, Some(0));
                    tree.add_node(Some(root), height, Some(1));
                    tree.root = root;
                    tree.set_branch_lengths_from_heights();
                    let pop = 4.0;
                    let mut chain = NativeChain::new(
                        tree, 5e-4, 1e-3, seed,
                        Target { columns: vec![], pop_size: pop },
                    );
                    chain.time_window_frac = frac;
                    let mut oracle_rng = chain.rng.clone();
                    assert_eq!(oracle_rng.next_below(1), 0);
                    let width = frac * height.max(1.0);
                    let next = height + (oracle_rng.next_f64() - 0.5) * 2.0 * width;
                    let reverse_width = frac * next.max(1.0);
                    let reversible = next > 1e-9 && (next-height).abs() <= reverse_width;
                    let expected = if reversible {
                        if next > height { reversible_up += 1; }
                        else { reversible_down += 1; }
                        let log_alpha = -(next-height)/pop + width.ln() - reverse_width.ln();
                        log_alpha >= 0.0 || oracle_rng.next_f64().max(1e-300).ln() < log_alpha
                    } else {
                        reverse_impossible += 1;
                        false
                    };
                    let actual = chain.slide_internal_node();
                    let expected_height = if expected { next } else { height };
                    if actual != expected || (chain.tree.nodes[root].height - expected_height).abs() > 1e-10 ||
                        chain.rng.snapshot() != oracle_rng.snapshot() {
                        mismatches += 1;
                    }
                }
            }
        }
        assert!(reverse_impossible > 0 && reversible_up > 0 && reversible_down > 0);
        assert_eq!(mismatches, 0, "native root slide differs from literal proposal-density oracle");
    }


    #[test]
    fn native_nni_reverse_uses_literal_probability_half() {
        let mut tree = Tree::new();
        let root = tree.add_node(None, 0.0, None);
        let unary = tree.add_node(Some(root), 0.0, None);
        let tip = tree.add_node(Some(root), 0.0, Some(0));
        let sibling = tree.add_node(Some(unary), 0.0, None);
        tree.add_node(Some(sibling), 0.0, Some(1));
        tree.add_node(Some(sibling), 0.0, Some(2));
        tree.nodes[root].height = 5.0;
        tree.nodes[unary].height = 4.0;
        tree.nodes[sibling].height = 2.0;
        tree.set_branch_lengths_from_heights();
        let mut mismatches = 0;
        let mut accepts = 0;
        let mut rejects = 0;
        for seed in 1..=64 {
            let mut chain = NativeChain::new(
                tree.clone(), 5e-4, 1e-3, seed,
                Target { columns: vec![], pop_size: 4.0 },
            );
            let prior = chain.log_post;
            assert!(prior.is_finite());
            let mut oracle = chain.rng.clone();
            // All three forward choices are forced. After reversal, there
            // are two eligible internal edges; the fixed-height target is
            // unchanged, so Metropolis acceptance is exactly 1/2.
            for _ in 0..3 { assert_eq!(oracle.next_below(1), 0); }
            let expected = oracle.next_f64() < 0.5;
            if expected { accepts += 1; } else { rejects += 1; }
            let actual = chain.nni();
            let expected_parent = if expected { unary } else { root };
            if actual != expected || chain.tree.nodes[tip].parent != Some(expected_parent)
                || chain.rng.snapshot() != oracle.snapshot()
                || (chain.log_post - prior).abs() > 1e-12 {
                mismatches += 1;
            }
        }
        assert!(accepts > 0 && rejects > 0);
        assert_eq!(mismatches, 0, "native NNI differs from literal reverse density");
    }

    #[test]
    fn native_chain_reproducible() {
        let build = || {
            let n = 5;
            let tree = star_tree(n, 4000.0);
            let columns = vec![(0..n).map(|i| Some((i % 2) as usize)).collect::<Vec<_>>()];
            let target = Target { columns, pop_size: 2000.0 };
            NativeChain::new(tree, 5e-4, 1e-3, 7, target)
        };
        let mut a = build();
        let mut b = build();
        a.run(200, 400, 5);
        b.run(200, 400, 5);
        assert_eq!(a.draws.len(), b.draws.len());
        for (da, db) in a.draws.iter().zip(b.draws.iter()) {
            assert!((da.log_post - db.log_post).abs() < 1e-12);
            assert!((da.gain - db.gain).abs() < 1e-15);
        }
    }

    #[test]
    fn labelled_coalescent_prior_is_independent_of_arena_order() {
        // Three tips: two sampled at 0, the third sampled at 2, tied
        // with the first merger. The last merger takes place at 5.
        // Hazard is one pair / N for both waiting intervals; each
        // specified pair contributes 1/N, not choose(k,2)/N.
        let pop = 4.0_f64;
        let expected = -5.0 / pop - 2.0 * pop.ln();
        let mut failures = Vec::new();
        for order in [[0,1,2,3,4], [4,3,2,1,0], [3,0,4,2,1], [2,4,1,3,0]] {
            let parent = [Some(3), Some(3), Some(4), Some(4), None];
            let height = [0.0,0.0,2.0,2.0,5.0];
            let mut inverse = [0; 5];
            for (i, old) in order.iter().enumerate() { inverse[*old] = i; }
            let mut tree = Tree::new();
            for old in order {
                tree.nodes.push(crate::tree::Node {
                    parent: parent[old].map(|p| inverse[p]),
                    children: vec![],
                    branch_len: 0.0,
                    taxon: if old < 3 { Some(old) } else { None },
                    height: height[old],
                });
            }
            for i in 0..5 {
                if let Some(p) = tree.nodes[i].parent { tree.nodes[p].children.push(i); }
            }
            tree.root = inverse[4];
            tree.set_branch_lengths_from_heights();
            let chain = NativeChain::new(tree, 0.001, 0.001, 7,
                Target { columns: vec![], pop_size: pop });
            let actual = chain.coalescent_log_prior();
            if (actual-expected).abs() > 1e-12 {
                failures.push((order,actual,expected));
            }
        }
        assert!(failures.is_empty(), "labelled tree prior mismatches: {:?}", failures);
    }
}

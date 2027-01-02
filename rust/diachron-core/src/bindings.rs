//! PyO3 bindings exposing the core to Python.
//!
//! The Python orchestration layer builds trees and character matrices, then
//! calls into this module for the heavy inner loops: the pruning likelihood and
//! the MCMC moves. The binding keeps the interface explicit and flat (indices
//! and arrays, no opaque handles leaking across the boundary) so the contract is
//! easy to audit and serialize.
//!
//! Trees cross the boundary as parallel arrays: `parent[i]` (negative for the
//! root), `branch_len[i]`, `height[i]`, and `taxon[i]` (negative for internal
//! nodes). Character columns are lists of per-taxon states where a negative
//! value means missing.

use pyo3::prelude::*;
use pyo3::exceptions::PyValueError;

use crate::pruning::{log_likelihood, log_likelihood_block, TipStates};
use crate::subst::{BinaryGainLoss, F81, Gtr, SubstModel};
use crate::tree::Tree;
use crate::rng::Rng;
use crate::geo;

fn build_tree(
    parent: &[i64],
    branch_len: &[f64],
    height: &[f64],
    taxon: &[i64],
    root: usize,
) -> PyResult<Tree> {
    let n = parent.len();
    if branch_len.len() != n || height.len() != n || taxon.len() != n {
        return Err(PyValueError::new_err("tree arrays length mismatch"));
    }
    if n == 0 || n > 10_000 || root >= n || parent[root] != -1 {
        return Err(PyValueError::new_err("invalid tree root or node count"));
    }
    if branch_len.iter().chain(height).any(|x| !x.is_finite() || *x < 0.0) {
        return Err(PyValueError::new_err("invalid tree branch length or height"));
    }
    // Construct directly from the arrays, tolerant of arbitrary node ordering
    // (a parent may be listed after its children). We fill nodes first, then
    // wire up the children lists in a second pass.
    let mut tree = Tree::new();
    for i in 0..n {
        tree.nodes.push(crate::tree::Node {
            parent: if parent[i] < 0 { None } else { Some(parent[i] as usize) },
            children: Vec::new(),
            branch_len: branch_len[i],
            taxon: if taxon[i] < 0 { None } else { Some(taxon[i] as usize) },
            height: height[i],
        });
    }
    for i in 0..n {
        if let Some(pp) = tree.nodes[i].parent {
            if pp >= n {
                return Err(PyValueError::new_err("parent index out of range"));
            }
            tree.nodes[pp].children.push(i);
        } else if i != root {
            return Err(PyValueError::new_err("multiple tree roots"));
        }
    }
    tree.root = root;
    if tree.postorder().len() != n {
        return Err(PyValueError::new_err("tree has unreachable nodes or a cycle"));
    }
    let mut tips = vec![false; tree.n_tips()];
    for node in &tree.nodes {
        match (node.children.is_empty(), node.taxon) {
            (true, Some(t)) if t < tips.len() && !tips[t] => tips[t] = true,
            (false, None) => (),
            _ => return Err(PyValueError::new_err("invalid or duplicate tree taxon index")),
        }
    }
    Ok(tree)
}

fn make_model(kind: &str, params: &[f64]) -> PyResult<Box<dyn SubstModel>> {
    match kind {
        "binary" => {
            // The transition kernel scales each finite rate before summing.
            // Their unscaled sum need not itself fit in f64.
            if params.len() != 2 || params.iter().any(|r| !r.is_finite() || *r <= 0.0)
            {
                return Err(PyValueError::new_err("binary model needs two positive, finite rates"));
            }
            Ok(Box::new(BinaryGainLoss::new(params[0], params[1])))
        }
        "f81" => {
            if !(2..=33).contains(&params.len())
                || params.iter().any(|p| !p.is_finite() || *p <= 0.0)
                || (params[1..].iter().sum::<f64>() - 1.0).abs() > 1e-9
            {
                return Err(PyValueError::new_err("invalid F81 rate or equilibrium frequencies"));
            }
            let rate = params[0];
            let pi = params[1..].to_vec();
            Ok(Box::new(F81::new(pi, rate)))
        }
        "gtr" => {
            let Some((header, rest)) = params.split_at_checked(2) else {
                return Err(PyValueError::new_err("GTR requires [n_states, rate, pi..., exchange...]"));
            };
            let n = header[0] as usize;
            if !(2..=32).contains(&n) || header[0] != n as f64 || rest.len() != n + n * n {
                return Err(PyValueError::new_err("invalid GTR dimensions"));
            }
            let model = Gtr::new(rest[..n].to_vec(), &rest[n..], header[1])
                .ok_or_else(|| PyValueError::new_err("invalid GTR frequencies or exchangeabilities"))?;
            Ok(Box::new(model))
        }
        _ => Err(PyValueError::new_err(format!("unknown model kind {kind}"))),
    }
}

fn validate_character(
    column: &[i64], n_tips: usize, n_states: usize,
) -> PyResult<()> {
    if column.len() != n_tips || column.iter().any(|&s| s >= n_states as i64) {
        return Err(PyValueError::new_err("character width or state disagrees with tree and model"));
    }
    Ok(())
}

fn validate_root_prior(prior: &[f64], n_states: usize) -> PyResult<()> {
    if prior.len() != n_states || prior.iter().any(|p| !p.is_finite() || *p < 0.0)
        || (prior.iter().sum::<f64>() - 1.0).abs() > 1e-9
    {
        return Err(PyValueError::new_err("invalid root probability vector"));
    }
    Ok(())
}

/// Log-likelihood of a single character column.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn char_log_likelihood(
    parent: Vec<i64>,
    branch_len: Vec<f64>,
    height: Vec<f64>,
    taxon: Vec<i64>,
    root: usize,
    model_kind: String,
    model_params: Vec<f64>,
    column: Vec<i64>,
    root_prior: Vec<f64>,
) -> PyResult<f64> {
    let tree = build_tree(&parent, &branch_len, &height, &taxon, root)?;
    let model = make_model(&model_kind, &model_params)?;
    validate_character(&column, tree.n_tips(), model.n_states())?;
    validate_root_prior(&root_prior, model.n_states())?;
    let states: Vec<Option<usize>> = column
        .iter()
        .map(|&s| if s < 0 { None } else { Some(s as usize) })
        .collect();
    let tips = TipStates { states: &states };
    Ok(log_likelihood(&tree, model.as_ref(), &tips, &root_prior))
}

/// Log-likelihood of a block of character columns sharing one tree and model.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn block_log_likelihood(
    parent: Vec<i64>,
    branch_len: Vec<f64>,
    height: Vec<f64>,
    taxon: Vec<i64>,
    root: usize,
    model_kind: String,
    model_params: Vec<f64>,
    columns: Vec<Vec<i64>>,
    root_prior: Vec<f64>,
) -> PyResult<f64> {
    let tree = build_tree(&parent, &branch_len, &height, &taxon, root)?;
    let model = make_model(&model_kind, &model_params)?;
    let n_tips = tree.n_tips();
    let n_states = model.n_states();
    validate_root_prior(&root_prior, n_states)?;
    if columns.len().saturating_mul(n_tips) > 8_000_000 {
        return Err(PyValueError::new_err("character block exceeds 8,000,000 cells"));
    }
    for column in &columns {
        validate_character(column, n_tips, n_states)?;
    }
    let cols: Vec<Vec<Option<usize>>> = columns
        .iter()
        .map(|col| {
            col.iter()
                .map(|&s| if s < 0 { None } else { Some(s as usize) })
                .collect()
        })
        .collect();
    Ok(log_likelihood_block(&tree, model.as_ref(), &cols, &root_prior))
}

/// Binary character scores with observed-mask conditioning and a site rate mixture.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (parent, branch_len, height, taxon, root, gain, loss, columns,
                    rate_categories, min_present, contacts=None))]
fn binary_character_scores(
    parent: Vec<i64>,
    branch_len: Vec<f64>,
    height: Vec<f64>,
    taxon: Vec<i64>,
    root: usize,
    gain: f64,
    loss: f64,
    columns: Vec<Vec<i64>>,
    rate_categories: Vec<f64>,
    min_present: usize,
    contacts: Option<Vec<(usize, usize, f64)>>,
) -> PyResult<Vec<f64>> {
    let tree = build_tree(&parent, &branch_len, &height, &taxon, root)?;
    let n_tips = tree.n_tips();
    let contacts = contacts.unwrap_or_default();
    validate_binary_mixture(n_tips, gain, loss, &rate_categories, min_present, &contacts)?;
    let cols = parse_binary_columns(columns, n_tips)?;
    let model = BinaryGainLoss::new(gain, loss);
    Ok(crate::pruning::binary_mixture_scores(
        &tree, &model, &cols, &model.stationary(), &rate_categories, min_present, &contacts,
    ))
}

fn parse_binary_columns(columns: Vec<Vec<i64>>, n_tips: usize) -> PyResult<Vec<Vec<Option<usize>>>> {
    if columns.len().saturating_mul(n_tips) > 8_000_000 || columns.iter().any(|col| {
        col.len() != n_tips || col.iter().any(|s| !(-1..=1).contains(s))
    }) {
        return Err(PyValueError::new_err("invalid binary mixture rates or character states"));
    }
    Ok(columns.into_iter().map(|col| {
        col.into_iter().map(|s| usize::try_from(s).ok()).collect()
    }).collect())
}

/// Derivative of the conditioned binary likelihood with respect to edge durations.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (parent, branch_len, height, taxon, root, gain, loss, columns,
                    rate_categories, min_present, contacts=None))]
fn binary_branch_gradient(
    parent: Vec<i64>, branch_len: Vec<f64>, height: Vec<f64>, taxon: Vec<i64>, root: usize,
    gain: f64, loss: f64, columns: Vec<Vec<i64>>, rate_categories: Vec<f64>,
    min_present: usize, contacts: Option<Vec<(usize, usize, f64)>>,
) -> PyResult<(f64, Vec<f64>)> {
    let tree = build_tree(&parent, &branch_len, &height, &taxon, root)?;
    let n_tips = tree.n_tips();
    let contacts = contacts.unwrap_or_default();
    validate_binary_mixture(n_tips, gain, loss, &rate_categories, min_present, &contacts)?;
    if columns.len().saturating_mul(parent.len()) > 16_000_000
        || branch_len.iter().enumerate().any(|(i, &len)| i != root && len <= 0.0) {
        return Err(PyValueError::new_err("branch scores require positive edge durations and a bounded workspace"));
    }
    let cols = parse_binary_columns(columns, n_tips)?;
    crate::pruning::binary_mixture_branch_gradient(
        &tree, &BinaryGainLoss::new(gain, loss), &cols, &rate_categories, min_present, &contacts,
    ).map_err(PyValueError::new_err)
}

fn validate_binary_mixture(
    n_tips: usize, gain: f64, loss: f64, rates: &[f64], minimum: usize,
    contacts: &[(usize, usize, f64)],
) -> PyResult<()> {
    if contacts.len() > 16
        || contacts.iter().any(|&(donor, recipient, intensity)| {
            donor >= n_tips || recipient >= n_tips || donor == recipient
                || !intensity.is_finite() || intensity < 0.0
        })
        || !contacts.iter().map(|(_, _, weight)| weight).sum::<f64>().is_finite()
        || minimum > 2 || rates.is_empty() || rates.len() > 32
        || rates.iter().any(|rate| !rate.is_finite() || *rate <= 0.0)
        || !gain.is_finite() || gain <= 0.0 || !loss.is_finite() || loss <= 0.0
    {
        return Err(PyValueError::new_err("invalid binary mixture rates or character states"));
    }
    Ok(())
}

/// Approximate subtree attachment plausibility by minimum binary changes.
#[pyfunction]
fn parsimony_placement_costs(
    parent: Vec<i64>, taxon: Vec<i64>, root: usize, detached: usize, columns: Vec<Vec<i64>>,
) -> PyResult<Vec<Option<u64>>> {
    if parent.len() > 10_000 || parent.len().saturating_mul(columns.len()) > 16_000_000 {
        return Err(PyValueError::new_err("oversized placement score workspace"));
    }
    let zeroes = vec![0.0; parent.len()];
    let tree = build_tree(&parent, &zeroes, &zeroes, &taxon, root)?;
    let cols = parse_binary_columns(columns, tree.n_tips())?;
    crate::placement::placement_costs(&tree, detached, &cols).map_err(PyValueError::new_err)
}

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn lexical_placement_likelihoods(
    parent: Vec<i64>, heights: Vec<f64>, taxon: Vec<i64>, root: usize, detached: usize,
    gain: f64, loss: f64, columns: Vec<Vec<i64>>,
) -> PyResult<Vec<Option<[f64; 3]>>> {
    if parent.len() > 10_000 || parent.len().saturating_mul(columns.len()) > 16_000_000 {
        return Err(PyValueError::new_err("oversized placement score workspace"));
    }
    let zeroes = vec![0.0; parent.len()];
    let tree = build_tree(&parent, &zeroes, &heights, &taxon, root)?;
    validate_binary_mixture(tree.n_tips(), gain, loss, &[1.], 0, &[])?;
    let cols = parse_binary_columns(columns, tree.n_tips())?;
    crate::placement::placement_likelihoods(&tree, detached, &BinaryGainLoss::new(gain, loss), &cols)
        .map_err(PyValueError::new_err)
}

/// Sample exact conditional binary patterns from observed-tip masks.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (parent, branch_len, height, taxon, root, gain, loss, masks,
                    rate_categories, min_present, seed, contacts=None))]
fn binary_conditioned_draws(
    parent: Vec<i64>, branch_len: Vec<f64>, height: Vec<f64>, taxon: Vec<i64>, root: usize,
    gain: f64, loss: f64, masks: Vec<Vec<bool>>, rate_categories: Vec<f64>, min_present: usize,
    seed: u64, contacts: Option<Vec<(usize, usize, f64)>>,
) -> PyResult<Vec<Vec<i64>>> {
    let tree = build_tree(&parent, &branch_len, &height, &taxon, root)?;
    let n_tips = tree.n_tips();
    let contacts = contacts.unwrap_or_default();
    validate_binary_mixture(n_tips, gain, loss, &rate_categories, min_present, &contacts)?;
    if masks.is_empty() || masks.len().saturating_mul(n_tips) > 8_000_000
        || masks.len().saturating_mul(tree.nodes.len()) > 16_000_000
        || masks.iter().any(|mask| mask.len() != n_tips
            || (min_present > 0 && mask.iter().filter(|&&observed| observed).count() <= min_present))
    {
        return Err(PyValueError::new_err("invalid or oversized conditional simulation mask"));
    }
    let model = BinaryGainLoss::new(gain, loss);
    crate::pruning::binary_conditioned_draws(
        &tree, &model, &masks, &model.stationary(), &rate_categories, min_present, &contacts,
        &mut Rng::seed_from_u64(seed),
    ).map_err(PyValueError::new_err)
}

/// A checkpointable RNG exposed to Python for reproducible sampling.
#[pyclass]
struct PyRng {
    inner: Rng,
}

#[pymethods]
impl PyRng {
    #[new]
    fn new(seed: u64) -> Self {
        PyRng { inner: Rng::seed_from_u64(seed) }
    }

    #[staticmethod]
    fn from_state(state: Vec<u64>) -> PyResult<Self> {
        if state.len() != 4 {
            return Err(PyValueError::new_err("rng state must have 4 words"));
        }
        Ok(PyRng {
            inner: Rng::from_state([state[0], state[1], state[2], state[3]]),
        })
    }

    fn snapshot(&self) -> Vec<u64> {
        self.inner.snapshot().to_vec()
    }

    fn uniform(&mut self) -> f64 {
        self.inner.next_f64()
    }

    fn spr_with_height(
        &mut self,
        parent: Vec<i64>,
        height: Vec<f64>,
        taxon: Vec<i64>,
        root: usize,
    ) -> PyResult<Option<(Vec<i64>, Vec<f64>, f64)>> {
        if height.len() != parent.len() {
            return Err(PyValueError::new_err("tree arrays length mismatch"));
        }
        let mut lengths = Vec::with_capacity(parent.len());
        for (node, &ancestor) in parent.iter().enumerate() {
            if ancestor < 0 {
                lengths.push(0.0);
            } else {
                let age = height.get(ancestor as usize)
                    .ok_or_else(|| PyValueError::new_err("parent index out of range"))?;
                lengths.push(age - height[node]);
            }
        }
        let mut tree = build_tree(&parent, &lengths, &height, &taxon, root)?;
        let result = crate::mcmc::spr_with_height(&mut tree, &mut self.inner);
        if !result.valid {
            return Ok(None);
        }
        let parents = tree.nodes.iter().map(|node| node.parent.map_or(-1, |id| id as i64)).collect();
        let heights = tree.nodes.iter().map(|node| node.height).collect();
        Ok(Some((parents, heights, result.log_hastings)))
    }

    fn normal(&mut self) -> f64 {
        self.inner.next_normal()
    }

    fn below(&mut self, n: usize) -> usize {
        self.inner.next_below(n)
    }
}

/// Brownian-on-sphere log density, exposed for the geographic likelihood.
#[pyfunction]
fn brownian_sphere_logpdf(
    lat1: f64,
    lon1: f64,
    lat2: f64,
    lon2: f64,
    sigma2_per_time: f64,
    t: f64,
) -> f64 {
    geo::brownian_sphere_logpdf(lat1, lon1, lat2, lon2, sigma2_per_time, t)
}

/// Great-circle distance in km.
#[pyfunction]
fn haversine_km(lat1: f64, lon1: f64, lat2: f64, lon2: f64) -> f64 {
    geo::haversine_km(lat1, lon1, lat2, lon2)
}

/// Discrete-gamma rate categories (median representatives, mean normalized to 1).
#[pyfunction]
fn discrete_gamma_rates(alpha: f64, k: usize) -> Vec<f64> {
    crate::rates::discrete_gamma_rates(alpha, k)
}

/// Run the native Rust MCMC chain and return thinned scalar draws.
///
/// Returns a list of (iteration, log_post, root_age, gain, loss) tuples. The tree
/// crosses as the usual parallel arrays; node heights carry the times.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn run_native_chain(
    parent: Vec<i64>,
    height: Vec<f64>,
    taxon: Vec<i64>,
    root: usize,
    gain: f64,
    loss: f64,
    columns: Vec<Vec<i64>>,
    pop_size: f64,
    seed: u64,
    warmup: u64,
    iterations: u64,
    thin: u64,
) -> PyResult<Vec<(u64, f64, f64, f64, f64)>> {
    // Reject malformed scientific inputs before constructing a target or
    // entering the sampler. The same tree contract is used by pruning.
    let n = parent.len();
    if n == 0 || n > 10_000 || height.len() != n || taxon.len() != n {
        return Err(PyValueError::new_err("invalid tree dimensions"));
    }
    if !gain.is_finite() || gain <= 0.0 || !loss.is_finite() || loss <= 0.0
        || !pop_size.is_finite() || pop_size <= 0.0
    {
        return Err(PyValueError::new_err("native chain requires positive finite rates and population"));
    }
    let mut lengths = Vec::with_capacity(n);
    for (node, &ancestor) in parent.iter().enumerate() {
        if ancestor < 0 {
            lengths.push(0.0);
        } else {
            let age = height.get(ancestor as usize)
                .ok_or_else(|| PyValueError::new_err("parent index out of range"))?;
            lengths.push(age - height[node]);
        }
    }
    let tree = build_tree(&parent, &lengths, &height, &taxon, root)?;
    // The public sampler uses a binary labelled-tree coalescent target.
    if tree.nodes.iter().any(|node| !node.children.is_empty() && node.children.len() != 2) {
        return Err(PyValueError::new_err("native chain requires a binary rooted tree"));
    }
    let n_tips = tree.n_tips();
    if columns.len().saturating_mul(n_tips) > 8_000_000 {
        return Err(PyValueError::new_err("character block exceeds 8,000,000 cells"));
    }
    for col in &columns {
        validate_character(col, n_tips, 2)?;
    }
    let cols: Vec<Vec<Option<usize>>> = columns.into_iter()
        .map(|col| col.into_iter().map(|s| usize::try_from(s).ok()).collect())
        .collect();
    let target = crate::chain::Target { columns: cols, pop_size };
    let mut chain = crate::chain::NativeChain::new(tree, gain, loss, seed, target);
    chain.run_checked(warmup, iterations, thin).map_err(PyValueError::new_err)?;
    Ok(chain
        .draws
        .iter()
        .map(|d| (d.iteration, d.log_post, d.root_age, d.gain, d.loss))
        .collect())
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(char_log_likelihood, m)?)?;
    m.add_function(wrap_pyfunction!(block_log_likelihood, m)?)?;
    m.add_function(wrap_pyfunction!(binary_character_scores, m)?)?;
    m.add_function(wrap_pyfunction!(binary_branch_gradient, m)?)?;
    m.add_function(wrap_pyfunction!(parsimony_placement_costs, m)?)?;
    m.add_function(wrap_pyfunction!(lexical_placement_likelihoods, m)?)?;
    m.add_function(wrap_pyfunction!(binary_conditioned_draws, m)?)?;
    m.add_function(wrap_pyfunction!(brownian_sphere_logpdf, m)?)?;
    m.add_function(wrap_pyfunction!(haversine_km, m)?)?;
    m.add_function(wrap_pyfunction!(discrete_gamma_rates, m)?)?;
    m.add_function(wrap_pyfunction!(run_native_chain, m)?)?;
    m.add_class::<PyRng>()?;
    Ok(())
}

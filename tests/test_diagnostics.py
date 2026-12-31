"""Tests for the MCMC diagnostics (gate G06/G14 support).

Each diagnostic is checked against a case with a known answer: iid draws give ESS
near the sample size and Rhat near one; a strongly autocorrelated AR(1) series
gives an ESS close to its analytic value; well-separated chains give a large
Rhat; and the Newick topology signature is invariant to branch lengths and node
ordering but distinguishes genuinely different shapes.
"""

from __future__ import annotations

import numpy as np
import pytest

from diachron.diagnostics import convergence as cv
from diachron.diagnostics import topology as tp


def test_iid_ess_near_n_and_rhat_near_one():
    rng = np.random.default_rng(0)
    x = rng.standard_normal((4, 2000))
    ess = cv.effective_sample_size(x)
    assert ess > 7000, ess
    assert abs(cv.split_rhat(x) - 1.0) < 0.02
    assert abs(cv.rank_normalized_rhat(x) - 1.0) < 0.02


def test_ar1_ess_matches_theory():
    # AR(1) with phi has asymptotic ESS factor (1 - phi) / (1 + phi).
    rng = np.random.default_rng(1)
    phi = 0.9
    n = 4000
    x = np.zeros((4, n))
    for c in range(4):
        for t in range(1, n):
            x[c, t] = phi * x[c, t - 1] + rng.standard_normal()
    ess = cv.effective_sample_size(x)
    theory = 4 * n * (1 - phi) / (1 + phi)
    # Within a factor of 1.6 of theory (Geyer estimator is conservative).
    assert theory / 1.6 < ess < theory * 1.6, f"ess {ess} vs theory {theory}"


def test_separated_chains_flag_nonconvergence():
    rng = np.random.default_rng(2)
    x = np.array([rng.standard_normal(1000) + 5 * k for k in range(4)])
    assert cv.split_rhat(x) > 1.5


def test_mcse_shrinks_with_ess():
    rng = np.random.default_rng(3)
    x = rng.standard_normal((4, 4000))
    mcse = cv.mcse_mean(x)
    # sd ~ 1, ess ~ 16000, so mcse ~ 1/sqrt(16000) ~ 0.008.
    assert 0.003 < mcse < 0.02, mcse


def test_topology_signature_invariances():
    nw1 = "((t0:1,t1:1):1,(t2:1,t3:1):1);"
    nw1_relabeled_bl = "((t1:9,t0:2):5,(t3:1,t2:7):3);"
    nw2 = "((t0:1,t2:1):1,(t1:1,t3:1):1);"
    assert tp._clade_signature(nw1) == tp._clade_signature(nw1_relabeled_bl)
    assert tp._clade_signature(nw1) != tp._clade_signature(nw2)


def test_topology_mixing_summary():
    nw1 = "((t0:1,t1:1):1,(t2:1,t3:1):1);"
    nw2 = "((t0:1,t2:1):1,(t1:1,t3:1):1);"
    summ = tp.topology_mixing_summary([nw1, nw1, nw2, nw1, nw2])
    assert summ["distinct"] == 2
    assert 0.0 < summ["switch_rate"] <= 1.0
    assert 0.0 < summ["map_prob"] <= 1.0


def test_clade_agreement():
    nw1 = "((t0:1,t1:1):1,(t2:1,t3:1):1);"
    nw2 = "((t0:1,t2:1):1,(t1:1,t3:1):1);"
    # Identical chains agree perfectly.
    assert tp.clade_agreement([nw1, nw1], [nw1, nw1]) == 1.0
    # Disjoint topology distributions agree less.
    assert tp.clade_agreement([nw1, nw1], [nw2, nw2]) < 1.0


def test_constant_separated_chains_have_no_effective_samples():
    x = np.broadcast_to(np.arange(4)[:, None], (4, 200))
    assert np.isinf(cv.split_rhat(x))
    assert cv.bulk_ess(x) == 0.0


def test_rank_folding_detects_different_scale():
    rng = np.random.default_rng(2901)
    x = rng.standard_normal((4, 1000)) * np.array([1, 1, 5, 5])[:, None]
    assert cv.split_rhat(x) < 1.01
    assert cv.rank_normalized_rhat(x) > 1.1


def test_clade_concordance_exposes_disjoint_chain_topologies():
    first = "((a:1,b:1):1,(c:1,d:1):1);"
    second = "((a:1,c:1):1,(b:1,d:1):1);"
    result = tp.between_chain_clades([[first] * 10, [second] * 10])
    assert result["clades_compared"] == 4
    assert result["maximum_chain_delta"] == 1.0
    assert result["mean_frequency_sd"] > 0.7


def test_scalar_diagnostics_are_scale_invariant_at_representable_extremes():
    rng = np.random.default_rng(1905)
    base = rng.standard_normal((4, 300)) + np.arange(4)[:, None] * 0.4
    expected_ess = cv.effective_sample_size(base)
    expected_rhat = cv.split_rhat(base)
    expected_mcse = cv.mcse_mean(base)
    for scale in (1e-200, 1e200):
        x = base * scale
        assert np.isclose(cv.effective_sample_size(x), expected_ess, rtol=1e-12)
        assert np.isclose(cv.split_rhat(x), expected_rhat, rtol=1e-12)
        assert np.isclose(cv.mcse_mean(x) / scale, expected_mcse, rtol=1e-12)


def test_rank_folded_diagnostic_handles_opposite_sign_extremes():
    base = np.tile(np.array([-1.0, -0.8, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0]), (4, 25))
    base[2:, 1::8] = -0.6
    expected = cv.rank_normalized_rhat(base)
    assert np.isfinite(expected)
    assert np.isclose(cv.rank_normalized_rhat(base * 1.7e308), expected)

def test_infinite_rank_location_is_not_hidden_by_constant_fold():
    # Two chains are each constant, but at different levels. Their folded
    # values are all equal, so only the location statistic is defined.
    for a, b in ((-1., 1.), (0., 12.), (-1e200, 1e200)):
        x = np.array([[a] * 8, [b] * 8])
        assert np.isinf(cv.split_rhat(x))
        assert np.isposinf(cv.rank_normalized_rhat(x))
    assert np.isnan(cv.rank_normalized_rhat(np.ones((2, 8))))
    # A finite location alone is not proof of convergence when fold is undefined.
    binary = np.tile([0., 1.], (2, 4))
    assert np.isfinite(cv.split_rhat(binary))
    assert np.isnan(cv.rank_normalized_rhat(binary))


def test_tail_ess_is_invariant_under_extreme_order_preserving_scaling():
    # All binary patterns at the smallest split length, including ties
    # and tails whose interpolated numeric threshold would overflow.
    for bits in range(256):
        x = np.array([1.0 if bits & (1 << i) else -1.0
                      for i in range(8)])[None, :]
        split = cv.split_chains(x)
        q05, q95 = np.quantile(split, [.05, .95])
        expected = min(cv.effective_sample_size((split <= q05).astype(float)),
                       cv.effective_sample_size((split >= q95).astype(float)))
        assert cv.tail_ess(x) == expected
        with np.errstate(over="raise", invalid="raise"):
            assert cv.tail_ess(x * 1e308) == expected
    # Singletons at each end with a larger sample and exact rank boundaries.
    x = np.arange(202.0).reshape(2, 101)
    split = cv.split_chains(x)
    q05, q95 = np.quantile(split, [.05, .95])
    expected = min(cv.effective_sample_size((split <= q05).astype(float)),
                   cv.effective_sample_size((split >= q95).astype(float)))
    assert cv.tail_ess(x) == expected


def test_internal_support_labels_are_not_ghost_taxa():
    plain = "((a:1,b:1):2,(c:1,d:1):3);"
    supported = "((a:1,b:1)95:2,(c:1,d:1)87:3)root;"
    assert tp._clade_signature(supported) == tp._clade_signature(plain)
    assert tp.topology_mixing_summary([plain, supported])["distinct"] == 1


def test_quoted_taxon_labels_and_comments_preserve_exact_identity():
    one = "(('a,b':1,'O''Brien':2)[note]:3,'x y':4);"
    two = "('x y':4,('O''Brien':2,'a,b':1):3);"
    expected = frozenset(
        [frozenset(["a,b", "O'Brien"]), frozenset(["a,b", "O'Brien", "x y"])]
    )
    assert tp._clade_signature(one) == expected
    assert tp._clade_signature(two) == expected


@pytest.mark.parametrize("newick", ["((a,b),(a,c));", "(a,b);junk", "(a,b):bad;"])
def test_invalid_topology_is_not_counted_as_a_posterior_draw(newick):
    with pytest.raises(ValueError):
        tp.topology_frequencies([newick])


def test_phylo_tree_serializes_literal_taxon_names_without_changing_clades():
    from diachron.models.tree import PhyloTree

    tree = PhyloTree([3, 3, 4, 4, -1], [0, 0, 0, 1, 2], [0, 1, 2, -1, -1],
                     {0: "a,b", 1: "O'Brien", 2: "x y"})
    assert tp._clade_signature(tree.newick()) == frozenset(
        [frozenset(["a,b", "O'Brien"]), frozenset(["a,b", "O'Brien", "x y"])]
    )

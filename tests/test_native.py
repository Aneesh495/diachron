"""Tests for the native Rust bindings: gamma rates and the native MCMC chain."""

from __future__ import annotations

from diachron import _core


def test_discrete_gamma_mean_one():
    for alpha in (0.1, 0.5, 1.0, 5.0):
        rates = _core.discrete_gamma_rates(alpha, 4)
        assert abs(sum(rates) / len(rates) - 1.0) < 1e-9
        assert all(r > 0 for r in rates)


def test_gamma_heterogeneity_spread():
    # Smaller alpha gives a wider spread of rate categories.
    narrow = _core.discrete_gamma_rates(100.0, 4)
    wide = _core.discrete_gamma_rates(0.2, 4)
    spread_narrow = max(narrow) - min(narrow)
    spread_wide = max(wide) - min(wide)
    assert spread_wide > spread_narrow


def _tiny_tree_inputs():
    parent = [4, 4, 5, 5, 6, 6, -1]
    height = [0.0, 0.0, 0.0, 0.0, 400.0, 600.0, 1000.0]
    taxon = [0, 1, 2, 3, -1, -1, -1]
    cols = [[1, 1, 0, 0], [1, 0, 1, 0], [0, 0, 1, 1]]
    return parent, height, taxon, cols


def test_native_chain_runs():
    parent, height, taxon, cols = _tiny_tree_inputs()
    draws = _core.run_native_chain(
        parent, height, taxon, 6, 5e-4, 1e-3, cols, 3000.0, 42, 300, 900, 10
    )
    assert len(draws) == 90
    # Each draw is (iteration, log_post, root_age, gain, loss).
    assert all(len(d) == 5 for d in draws)
    assert all(d[1] == d[1] for d in draws)  # finite log posteriors (not NaN)
    assert all(d[2] > 0 for d in draws)  # positive root ages


def test_native_chain_reproducible():
    parent, height, taxon, cols = _tiny_tree_inputs()
    a = _core.run_native_chain(parent, height, taxon, 6, 5e-4, 1e-3, cols, 3000.0, 7, 200, 400, 5)
    b = _core.run_native_chain(parent, height, taxon, 6, 5e-4, 1e-3, cols, 3000.0, 7, 200, 400, 5)
    assert a == b


def test_native_chain_different_seeds_differ():
    parent, height, taxon, cols = _tiny_tree_inputs()
    a = _core.run_native_chain(parent, height, taxon, 6, 5e-4, 1e-3, cols, 3000.0, 1, 200, 400, 5)
    b = _core.run_native_chain(parent, height, taxon, 6, 5e-4, 1e-3, cols, 3000.0, 2, 200, 400, 5)
    assert a != b


def test_invalid_pruning_inputs_raise_value_error():
    import pytest

    tree = ([-1, 0, 0], [0.0, 1.0, 1.0], [1.0, 0.0, 0.0], [-1, 0, 1], 0)
    with pytest.raises(ValueError, match="character width or state"):
        _core.char_log_likelihood(*tree, "binary", [0.4, 0.4], [1], [0.5, 0.5])
    with pytest.raises(ValueError, match="root probability"):
        _core.block_log_likelihood(*tree, "binary", [0.4, 0.4], [[0, 1]], [0.9, 0.9])
    with pytest.raises(ValueError, match="equilibrium frequencies"):
        _core.block_log_likelihood(*tree, "f81", [0.1, 0.2, 0.7], [[0, 1]], [0.5, 0.5])


def test_gtr_thin_branch_two_hop_likelihood_retains_mass():
    import math
    from diachron import _core

    t = 1e-20
    # Symmetric three-state chain 0--1--2, stationary masses 1/3.
    # The normalized neighbor rate is 3/4; 0->2 needs two jumps.
    params = [3., 1., 1/3, 1/3, 1/3, 0.,1.,0., 1.,0.,1., 0.,1.,0.]
    value = _core.char_log_likelihood([-1,0,0], [0.,t,t], [t,0.,0.],
                                      [-1,0,1], 0, "gtr", params, [2,-1], [1.,0.,0.])
    expected = math.log(0.5 * 0.75**2 * t**2)
    print(f"GTR thin two-hop log likelihood: {value}, expected {expected}")
    assert abs(value - expected) < 1e-10


def test_binary_binding_accepts_finite_rates_with_overflowing_sum():
    import math

    t = 1e-308
    tree = ([-1, 0, 0], [0.0, t, t], [t, 0.0, 0.0], [-1, 0, 1], 0)
    for gain, loss in [(1e308, 1e308), (1.5e308, 0.8e308), (0.8e308, 1.5e308)]:
        rate_scale = max(gain, loss)
        total_scaled = gain / rate_scale + loss / rate_scale
        mass = (gain / rate_scale) / total_scaled * -math.expm1(-rate_scale * t * total_scaled)
        expected = math.log(mass)
        observed = _core.char_log_likelihood(*tree, "binary", [gain, loss], [1, -1], [1.0, 0.0])
        block = _core.block_log_likelihood(
            *tree, "binary", [gain, loss], [[1, -1], [1, -1]], [1.0, 0.0]
        )
        assert abs(observed - expected) < 1e-12
        assert abs(block - 2 * expected) < 1e-12


def test_binary_binding_still_rejects_invalid_individual_rates():
    import pytest

    tree = ([-1, 0, 0], [0.0, 1.0, 1.0], [1.0, 0.0, 0.0], [-1, 0, 1], 0)
    for rates in ([0.0, 1.0], [-1.0, 1.0], [float("inf"), 1.0], [1.0, float("nan")]):
        with pytest.raises(ValueError, match="positive, finite rates"):
            _core.char_log_likelihood(*tree, "binary", rates, [1, -1], [1.0, 0.0])


def test_native_chain_labelled_prior_matches_serial_sampling_oracle():
    import math

    # The first proposal changes a scalar rate, leaving all tree times fixed.
    # Compare two specific arena permutations through the real Python binding.
    seed = next(s for s in range(1, 100) if _core.PyRng(s).below(5) in (0, 1))
    parent = [3, 3, 4, 4, -1]
    heights = [0.0, 0.0, 2.0, 2.0, 5.0]
    taxa = [0, 1, 2, -1, -1]
    for order in ([0, 1, 2, 3, 4], [4, 3, 2, 1, 0], [3, 0, 4, 2, 1]):
        inverse = {old: new for new, old in enumerate(order)}
        draws = _core.run_native_chain(
            [inverse[parent[i]] if parent[i] >= 0 else -1 for i in order],
            [heights[i] for i in order], [taxa[i] for i in order], inverse[4],
            0.001, 0.001, [], 4.0, seed, 0, 1, 1,
        )
        assert len(draws) == 1
        _, actual, root_age, gain, loss = draws[0]
        assert root_age == 5.0
        expected = -5.0 / 4.0 - 2 * math.log(4.0) + 2 * math.log(1000.0) - 1000.0 * (gain + loss)
        assert abs(actual - expected) < 1e-12


def test_native_chain_rejects_invalid_scientific_states_before_sampling():
    import math

    parent, height, taxon, cols = _tiny_tree_inputs()
    baseline = [parent, height, taxon, 6, 5e-4, 1e-3, cols, 3000.0, 42, 0, 1, 1]
    cases = {
        "root out of bounds": {3: 7},
        "not the root": {3: 2},
        "disconnected component": {0: [4, 4, 5, 5, 6, -1, -1]},
        "duplicate tip": {2: [0, 0, 2, 3, -1, -1, -1]},
        "nonfinite age": {1: [0.0, 0.0, 0.0, 0.0, float("nan"), 600.0, 1000.0]},
        "negative duration": {1: [0.0, 0.0, 0.0, 0.0, 1200.0, 600.0, 1000.0]},
        "unsupported unary": {0: [4, 5, 5, 5, 6, 6, -1]},
        "invalid state": {6: [[1, 2, 0, 0]]},
        "missing column width": {6: [[1, 0]]},
        "zero rate": {4: 0.0},
        "nonfinite rate": {5: float("inf")},
        "zero population": {7: 0.0},
        "zero thinning": {11: 0},
        "iteration overflow": {9: (1 << 64) - 1, 10: 1},
    }
    errors = []
    for label, changes in cases.items():
        args = baseline.copy()
        for index, value in changes.items():
            args[index] = value
        try:
            draws = _core.run_native_chain(*args)
        except ValueError:
            continue
        except BaseException as exc:
            if type(exc).__name__ != "PanicException":
                raise
            errors.append((label, "native panic"))
        else:
            errors.append((label, f"returned {len(draws)} draws"))
    # An impossible observed character on zero-duration branches has no
    # finite starting target. A scalar-only first proposal cannot change that.
    scalar_seed = next(s for s in range(1, 100) if _core.PyRng(s).below(5) in (0, 1))
    impossible = ([-1, 0, 0], [0.0, 0.0, 0.0], [-1, 0, 1],
                  0, 0.001, 0.001, [[0, 1]], 4.0, scalar_seed, 0, 1, 1)
    try:
        draws = _core.run_native_chain(*impossible)
    except ValueError:
        pass
    else:
        errors.append(("nonfinite initial posterior", repr(draws)))
    assert not errors, errors
    valid = _core.run_native_chain(*baseline)
    assert len(valid) == 1 and all(math.isfinite(v) for v in valid[0])

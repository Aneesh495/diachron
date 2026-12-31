"""Topology mixing diagnostics.

Scalar ESS does not tell us whether the discrete tree topology mixed, so we
summarize topology sampling directly: how often each distinct topology appears,
how often the sampled topology changes between consecutive draws (a proxy for
mixing speed), and whether independent chains agree on the posterior over clades.

Topologies are identified by their set of clades (bipartitions induced by each
internal node), which is invariant to node-index relabeling, so two trees with
the same shape and tip labels are recognized as the same topology.
"""

from __future__ import annotations

from collections import Counter
import math
import re


def _clade_signature(newick: str) -> frozenset[frozenset[str]]:
    """Parse rooted Newick clades without treating node annotations as taxa."""
    pos = 0
    clades: set[frozenset[str]] = set()
    seen: set[str] = set()
    frames: list[set[str]] = []
    delimiters = "():,;[]"

    def trivia() -> None:
        nonlocal pos
        while pos < len(newick):
            if newick[pos].isspace():
                pos += 1
            elif newick[pos] == "[":
                depth = 1
                pos += 1
                while pos < len(newick) and depth:
                    depth += int(newick[pos] == "[") - int(newick[pos] == "]")
                    pos += 1
                if depth:
                    raise ValueError("unterminated Newick comment")
            else:
                break

    def look() -> str:
        trivia()
        return newick[pos] if pos < len(newick) else ""

    def label() -> str:
        nonlocal pos
        if look() == "'":
            pos += 1
            chars: list[str] = []
            while pos < len(newick):
                ch = newick[pos]
                pos += 1
                if ch == "'":
                    if pos < len(newick) and newick[pos] == "'":
                        chars.append("'")
                        pos += 1
                    else:
                        return "".join(chars)
                else:
                    chars.append(ch)
            raise ValueError("unterminated quoted Newick label")
        start = pos
        while pos < len(newick) and not newick[pos].isspace() and newick[pos] not in delimiters:
            pos += 1
        return newick[start:pos]

    def length() -> None:
        nonlocal pos
        if look() != ":":
            return
        pos += 1
        trivia()
        match = re.match(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?", newick[pos:])
        if match is None or not math.isfinite(float(match.group(0))):
            raise ValueError("invalid Newick branch length")
        pos += len(match.group(0))

    while True:
        token = look()
        if token == "(":
            frames.append(set())
            pos += 1
            continue
        if not token or token in delimiters:
            raise ValueError("expected a Newick tip or subtree")
        tip = label()
        if not tip or tip in seen:
            raise ValueError("empty or duplicate Newick taxon")
        seen.add(tip)
        length()
        completed = {tip}

        # Complete internal subtrees iteratively. This handles deep valid
        # trees without relying on the Python recursion limit.
        while frames:
            frames[-1].update(completed)
            token = look()
            if token == ",":
                pos += 1
                break
            if token != ")":
                raise ValueError("expected Newick child separator or closing parenthesis")
            pos += 1
            completed = frames.pop()
            token = look()
            if token and token not in delimiters:
                label()  # internal support/name, never a tip
            length()
            clades.add(frozenset(completed))
        else:
            if look() == ";":
                pos += 1
            if look():
                raise ValueError("trailing content after Newick tree")
            return frozenset(clades)


def topology_frequencies(newicks: list[str]) -> Counter:
    """Count how often each distinct topology appears across the draws."""
    sigs = [_clade_signature(nw) for nw in newicks]
    return Counter(sigs)


def topology_mixing_summary(newicks: list[str]) -> dict:
    """Summarize topology sampling for a single chain.

    Returns the number of distinct topologies, the fraction of consecutive draws
    where the topology changed (the switch rate), and the posterior probability of
    the most frequent topology.
    """
    if not newicks:
        return {"distinct": 0, "switch_rate": 0.0, "map_prob": 0.0}
    sigs = [_clade_signature(nw) for nw in newicks]
    switches = sum(1 for a, b in zip(sigs[:-1], sigs[1:]) if a != b)
    freqs = Counter(sigs)
    map_count = max(freqs.values())
    return {
        "distinct": len(freqs),
        "switch_rate": switches / max(len(sigs) - 1, 1),
        "map_prob": map_count / len(sigs),
    }


def clade_posteriors(newicks: list[str]) -> dict[frozenset[str], float]:
    """Posterior probability of each clade across the draws."""
    n = len(newicks)
    if n == 0:
        return {}
    counts: Counter = Counter()
    for nw in newicks:
        for clade in _clade_signature(nw):
            counts[clade] += 1
    return {clade: c / n for clade, c in counts.items()}


def clade_agreement(newicks_a: list[str], newicks_b: list[str]) -> float:
    """Agreement between two chains' clade posteriors.

    Returns one minus the mean absolute difference in clade probability over the
    union of clades seen in either chain. A value near 1 means the chains agree on
    the posterior tree distribution; a low value flags a mixing or convergence
    problem that scalar Rhat might miss.
    """
    pa = clade_posteriors(newicks_a)
    pb = clade_posteriors(newicks_b)
    clades = set(pa) | set(pb)
    if not clades:
        return 1.0
    diff = sum(abs(pa.get(c, 0.0) - pb.get(c, 0.0)) for c in clades) / len(clades)
    return 1.0 - diff


def between_chain_clades(
    chains: list[list[str]], minimum_pooled_frequency: float = 0.1,
) -> dict:
    """Compare nontrivial clade frequencies without dilution by rare splits."""
    import numpy as np

    if len(chains) < 2 or any(not chain for chain in chains):
        return {"clades_compared": 0, "mean_frequency_sd": None, "maximum_chain_delta": None}
    posterior = [clade_posteriors(chain) for chain in chains]
    all_clades = set().union(*(set(frequencies) for frequencies in posterior))
    n_tips = max((len(clade) for clade in all_clades), default=0)
    values = [
        [frequencies.get(clade, 0.0) for frequencies in posterior]
        for clade in all_clades if 1 < len(clade) < n_tips
    ]
    selected = np.asarray([
        frequencies for frequencies in values
        if np.mean(frequencies) >= minimum_pooled_frequency
    ])
    if not selected.size:
        return {"clades_compared": 0, "mean_frequency_sd": None, "maximum_chain_delta": None}
    return {
        "clades_compared": int(selected.shape[0]),
        "minimum_pooled_frequency": minimum_pooled_frequency,
        "mean_frequency_sd": float(selected.std(axis=1, ddof=1).mean()),
        "maximum_chain_delta": float(np.ptp(selected, axis=1).max()),
    }

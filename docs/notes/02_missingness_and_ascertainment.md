# Note 2: Missingness and ascertainment

Two selection effects shape the likelihood, and conflating them would bias
inference.

The first is missingness. A missing cell is not an absence: the pruning likelihood
marginalizes a missing tip over all states, while an absent tip is pinned to state
0. The test suite confirms the likelihood of a pattern with a missing tip is
strictly greater than the same pattern with that tip set absent, because
marginalizing admits both possibilities. If missing were silently treated as
absent, the model would overstate how much a sparsely-attested language is known
to lack, and would pull the tree toward spurious shared absences.

The second is ascertainment. Only variable characters are kept, so the kept set is
conditioned on not being constant. The correction divides each character's
likelihood by the probability that a character is variable under the current tree
and model, computed by running the pruning likelihood on the all-absent and
all-present patterns and summing. The validation is a direct simulation: the
analytic variable-probability matches the fraction of forward simulations that
come out variable, to within 0.005 over 400000 draws. This is the specific point
the brief warns about: a generic ascertainment correction for a different
selection scheme would not reproduce the simulated fraction, so matching the
actual selection is what makes the correction correct rather than merely present.

A negative result worth keeping: on the study corpus, turning ascertainment off
did not move the root-age estimate materially (Note 10). That does not make the
correction optional; it changes likelihood values and the relative fit of
constant-heavy versus variable-heavy regimes, which matters for model comparison
even where it does not move a particular scalar endpoint.

### Rare retention mass

The native binary scorer retains the six-state count automaton (presence
count capped at two, plus a flag indicating any observed absence). In
ordinary probability space the root-supported selected buckets can all
underflow, even though every transition is representable. When the mixed
selection probability falls below the smallest normal binary64 number,
the scorer repeats the selected-count recurrence in the log semiring:
each child projection uses log-sum-exp over states, the bucket convolution
uses addition and log-sum-exp, and the root prior, contact weights and
rate average are combined before the final conditional likelihood ratio.
Exactly impossible bucket paths remain negative infinity. The fallback
cost is linear in nodes, rate categories and contact components for a
fixed six-bucket automaton; the ordinary cached mixture remains unchanged.
This cannot recover a transition already rounded to zero. The reverse
gradient still uses probability-space count messages and explicitly
rejects a component requiring the log fallback rather than returning a
misleading gradient. Conditional simulation uses the same log-count recurrence when the
linear mixture mass is subnormal or zero; ordinary draws retain their
original probability-space path and seeded order.

The native regression fixes a three-tip star with a pinned absent root,
gain probability of approximately 5e-201 and two-present/one-absent
retention. Each of the three permutations has conditional log mass
(-\log 3), even though all unconditioned masses are below binary64
range. A separately enumerated rare weighted-copy case exercises
the contact normalizer and inconsistent copy states. Zero-length
branches remain genuinely impossible.

### Conditional simulation below the linear mass range

For rare retained events, selecting mixture components by raw linear
weights can produce an all-zero vector despite mathematically nonzero
mass. The native sampler now recomputes the full mask/component mixture in
the log semiring when its linear normalizer falls below the smallest normal
binary64 number. Before each categorical draw it subtracts the finite
maximum log weight and exponentiates relative weights. It samples the
root state and selected count bucket, then walks child count splits
backward using log prefix convolutions, log transition weights and log
child messages. Thus the selected conditional law does not depend on
representability of the unconditional retention probability. Exact zero
remains impossible. For ordinary masses the existing seeded linear
path is unchanged. Upward messages are still reused per mask/component.
Time remains linear in tree size for a fixed six-bucket automaton; the
log fallback costs more transcendental operations, not rejection draws.
The method cannot recover a transition already rounded to zero and does
not establish support for rare-event probability-space gradients.

Native seeded draws exercise a pinned-root star with two rare gains:
three equiprobable retained patterns and a separately enumerated 3:1:1
weighted-copy distribution. Impossible masks and zero-length all-absent
branches still return errors, not fabricated samples.

# Note 4: The pruning likelihood

The pruning recursion is the one piece of the engine that must be both fast and
exactly right, because everything downstream multiplies through it. Two decisions
make it trustworthy.

First, validation against an independent oracle. The enumerator sums the joint
probability over every internal-state assignment with no shared code path to the
recursion, and the two agree to within 1e-9 over 1200 random tiny trees. Writing
the oracle in a second language (the Rust enumerator and a separate Python one)
guards against a shared transcription bug: an error reproduced in both would have
to be independently reinvented, which an enumeration over states will not do.

Second, log-space scaling. Without rescaling, the conditional likelihood vectors
underflow on deep trees and the log likelihood becomes negative infinity. At each
internal node the vector is divided by its maximum and the log of that maximum is
accumulated; a 200-tip caterpillar that underflows without this returns a finite
value with it. The scaling is exact, not approximate: it factors a positive
constant out of a product and adds its log back, so no precision is traded for
stability.

A measured aside: on a 60-tip tree the binding evaluates roughly ten thousand
character likelihoods per second, which is what makes the Python-driven MCMC
practical despite crossing the language boundary on every step.

## When normalized probability vectors lose rare supported states

Scaling each conditional vector by its largest element protects the
overall subtree mass, but cannot protect every component. For a two-tip
tree with a pinned root state 0 and two observed state-1 tips, the
likelihood is `P01(t)^2`. With symmetric gain/loss 0.5 and
`t = 1e-200`, each transition is approximately `5e-201`, which is
representable, whereas their product is approximately `2.5e-401`,
which is not. The independent finite log score is approximately
`-922.4203315587382`, not negative infinity.

The fast scaled scorer remains the common path. When a normalized
subtree loses all linear mass or the root dot product is zero/subnormal,
a separate postorder traversal keeps log conditional likelihoods:
`L_i(v) = sum_child logsumexp_j(log(P_ij(t_child)) + L_j(child))`.
An exact zero transition remains negative infinity. The root combines
log priors with the same shifted sum. The recurrence uses the max shift
and stable `log1p` pairwise accumulation; see [Blanchard, Higham &
Higham, Accurate Computation of the Log-Sum-Exp and Softmax Functions](https://arxiv.org/abs/1909.03469).

The fallback uses O(nodes × states) space and O(edges × states²) work,
with additional log/exp operations compared to the linear scorer.
It cannot recover transitions that were themselves rounded to zero.
The binary block and unconditioned mixture pattern scores share the same
fallback; ascertainment normalizers are a separate calculation. A reverse
gradient whose linear messages lose required mass is rejected rather
than manufactured from the log-only score. This is a measured numerical
boundary case, not a claim about historical-language inference accuracy.

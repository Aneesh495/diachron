# Note 10: Prior sensitivity

Fifteen configurations completed the protocol 2 synthetic diagnostic at
`11fe5e485071f3984dec09090525354d89a0e4da`. Each used two chains, 500 warmup
iterations and 1500 sampling iterations. The exact configurations, root
samples' quantiles and descriptive shifts are in
[the saved report](../results/sensitivity-v2.json).

This diagnostic does not establish robustness. In particular, the
coalescent-size settings produced substantially different root means. Short
chains, distinct topology modes and changes to the prior can all cause those
shifts. The experiment does not isolate their contributions. An earlier
version of this note claimed that the estimate was stable across these tree
priors. The saved result does not support that claim.

The calibration subset removes alternate synthetic attestation records before
deriving a root constraint. It can preserve the oldest attestation, so it does
not guarantee a weaker root constraint. For observed IE-CoR, dating evidence
is attached to terminal varieties. EDH inscriptions have no resolved mapping
to these tips and do not calibrate the posterior. Halving the EDH list would
not test sensitivity to IE-CoR dates.

An observed calibration intervention must state which terminal densities
change and which replacement prior keeps a historical tip's age latent. Loan
removal must propagate uncertain absences to missing observations. Alternative
cognacy assignments require an explicit transformation of source judgments.
Every intervention needs its own saved model and source reconstruction.

The decision rule remains: a historical conclusion is stable only if relevant
fits converge and their changes remain within the declared comparison scope.
Small differences between unconverged fits are insufficient evidence of
robustness. Large differences are a reason to investigate the prior, data
transformation and mixing separately.


### Labelled topology density in the native sampler

For k extant lineages at age t, every unordered pair has constant hazard 1/N.
The probability of no coalescence in a waiting interval dt therefore contributes
\(-{k \choose 2}dt/N\) to the log density. The density of the particular pair
identified by the labelled tree contributes \(-\log N\) at its merger, not
\(\log({k \choose 2}/N)\). Multiplying by the number of pairs at each event
would instead marginalize the identities and introduce a topology/time-dependent
factor into the native posterior. The Python labelled-tree prior already uses
the individual pair term. A tip sampled at the same age as a merger enters
before evaluating the merger hazard; arbitrary arena index order is immaterial.

The Rust sampler's binary-tree density now uses these same factors, validates
the lineage count and rejects unsupported multifurcating mergers; internal
unary vertices in native move fixtures are pass-throughs, not pair events.
The native regression enumerates four node orderings of a three-tip serially
sampled tree (two tips at 0, third at age 2, mergers at 2 and 5). At N=4, the
literal density is -5/4 - 2 log(4), irrespective of storage order. The Python
binding additionally checks the complete first-step posterior (with a scalar
rate proposal, no observed columns and explicit exponential rate priors).
This verifies a bounded density contract, not convergence or calibrated
historical date accuracy.


### Native sampling input and initialization contract

The native labelled-tree sampler is defined for a rooted binary topology
with unique tip indices, finite nonnegative times and edge durations, a
positive finite population scale and gain/loss rates, and binary observed
characters (negative values represent missing observations). Tree arrays
are validated by the same structural checker as the likelihood binding.
Thinning must be positive and the total warmup-plus-sampling count must
fit the iteration counter. The initial log posterior must be finite;
otherwise a returned chain would be an invalid numerical sample rather
than evidence about a posterior. The checked entrypoint rejects this case
before any proposal. Proposals that leave the finite valid target are
rejected rather than retaining invalid numerical state. These checks
are input/initialization guarantees, not convergence diagnostics.

The public Python binding is exercised with malformed topology, nonfinite
ages, inverted edges, invalid or short character columns, invalid rates
and population, zero thinning and overflowing iteration count. A zero-time
tree with contradictory observed tip states has zero likelihood and must
not produce a draw from a nonfinite initial posterior. Existing seeded
valid chains remain tested separately; reproducibility is not convergence.

# Analytic two-state transitions

For generator Q = [[-a,a],[b,-b]], the nonzero relaxation rate is a+b and the stationary probabilities are b/(a+b), a/(a+b). For finite nonnegative t, let e=exp(-(a+b)t) and c=-expm1(-(a+b)t). The transition rows are [e+c*pi0,c*pi1] and [c*pi0,e+c*pi1]. This avoids cancellation in short-branch change probabilities and preserves rare stationary diagonal mass without subtracting from one.

Scale a and b by their maximum before adding or forming stationary ratios. Compute the rate-time product from that scale and the scaled sum to avoid premature overflow of a+b. An all-zero generator remains the identity; unsupported or nonfinite inputs retain the existing general path. The four-state and larger fallback is unchanged.

The analytic route uses constant work, whereas the mixed-rate uniformization route previously performed O(log(lambda*t)) matrix squarings for extremely rare two-state frequencies. The ignored timing experiment is explicitly run by CI in release mode: five batches of 256 calls, the same four branch times, reported median and range per call. These are hosted-run observations, not a portable latency guarantee. Existing analytic rare-state tests, a larger nonuniform lumpable four-state regression, and normal native/Python acceptance remain in place.

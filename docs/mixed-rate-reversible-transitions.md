# Reversible transition matrices with mixed rate scales

For a symmetric four-state two-block generator with cross-edge rate r, the mass in the opposite block from a fixed initial state is (1−exp(−4rt))/2. The spectral method can lose the slow mode when fast and slow edges share a connected component. The native test exercises four bridge ratios and three relaxation times.

When the smallest positive edge is below 1e−10 of the maximum exit rate, finite nonnegative branch lengths use nonnegative uniformization at a scaled time (lambda times step <= 0.01), followed by repeated matrix squaring. All probabilities remain positive sums; normalize each full row multiplicatively after each squaring to prevent amplification of truncation and floating-point row-sum errors. Reconstructing the diagonal by complement instead would lose tiny stationary probabilities; the existing analytic two-state tests guard against that. The regular spectral path and existing short-time path remain otherwise unchanged.

This is a pragmatic conditioning guard, not a universal relative-error certificate. Complexity is O(n^3 (n + log2(1 + lambda t))) time with O(n^2) memory for the fallback. Tests compare the analytic mass, row conservation, symmetry and the semigroup identity; arbitrary nonuniform stationary distributions and performance overhead merit further analysis.

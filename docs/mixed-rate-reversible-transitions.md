# Reversible transition matrices with mixed rate scales

For a symmetric four-state two-block generator with cross-edge rate r, the mass in the opposite block from a fixed initial state is (1−exp(−4rt))/2. The spectral method can lose the slow mode when fast and slow edges share a connected component. The native test exercises four bridge ratios and three relaxation times.

When the smallest positive edge is below 1e−10 of the maximum exit rate, finite nonnegative branch lengths use nonnegative uniformization at a scaled time (lambda times step <= 0.01), followed by repeated matrix squaring. All probabilities remain positive sums; normalize each full row multiplicatively after each squaring to prevent amplification of truncation and floating-point row-sum errors. Reconstructing the diagonal by complement instead would lose tiny stationary probabilities; the existing analytic two-state tests guard against that. The regular spectral path and existing short-time path remain otherwise unchanged.

This is a pragmatic conditioning guard, not a universal relative-error certificate. Complexity is O(n^3 (n + log2(1 + lambda t))) time with O(n^2) memory for the fallback. Tests compare the analytic mass, row conservation, symmetry and the semigroup identity; arbitrary nonuniform stationary distributions and performance overhead merit further analysis.

### Physical rate-time overflow

The GTR wrapper normally evaluates the unit-expectation generator at dimensionless time r t. The product can overflow while both operands and the physical generator r Q remain representable. A mixed-rate chain can then have a finite slow bridge exponent r q_ij t; treating all negative eigenmodes as saturated returns the stationary distribution too early. On this exceptional finite-duration path evaluate the same nonnegative short-step Poisson series and repeated squaring using the physical generator and original duration. The common positive rate scale preserves eigenvectors, so the spectral fallback scales each eigenvalue before multiplying by duration. The ordinary dimensionless branch remains unchanged. A four-state nonuniform lumpable bridge independently verifies both directions of cross-group probability and row mass at two rates and two finite slow-mode exponents. This is a numerical representation boundary, not a newly validated scientific prior range.

### Physical rate-time underflow

A dimensionless product can also round to zero or to a low-precision
subnormal while an individual physical exit rate still produces a
representable transition. For example, a stationary mass of 10^-200,
expected event rate 10^-200 and positive duration 10^-150 can yield a
physical exit rate near 0.5, and a forward probability near 5×10^-151.
Returning identity would lose that probability. Use the validated physical
generator for finite positive durations when the dimensionless product
is zero or subnormal as well as when it overflows. Exact duration zero
still returns identity before this selection.

The independent two-state oracle computes the change mass with expm1
from the public physical generator; tests cover both zero and partially
quantized subnormal dimensionless time, conserved rows and representable
reverse probabilities. The ordinary normal dimensionless path is unchanged.

## Representability of the physical generator

The GTR constructor exposes both the normalized reversible model and the physical generator \(Q=r Q_*\). Its two transition paths must describe the same positive off-diagonal support. For example, with three equally likely states and equal exchangeabilities, every off-diagonal unit rate is 0.5. At the smallest positive binary64 rate, multiplying by 0.5 rounds these six entries to zero, while the normalized transition at a sufficiently long finite time still has positive off-diagonal probability. A public zero-rate edge cannot represent that model. The constructor therefore rejects a physical scaling that erases a positive normalized entry (or produces a nonfinite value). Genuine zero exchangeabilities remain allowed; positive subnormal physical entries are accepted when their support is retained. This is a representability guard, not a claim of exact relative accuracy for all subnormal rates or an empirical phylogenetic limitation.

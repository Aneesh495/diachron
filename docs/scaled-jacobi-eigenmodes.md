# Scale-invariant cyclic Jacobi diagonalization

For a finite real symmetric matrix A and a positive scalar s, A/s has
the same orthonormal eigenvectors as A, and its eigenvalues are λ/s.
The previous fixed absolute off-diagonal norm threshold (1e-14) treated
a uniformly small but strongly coupled matrix as diagonal. Squaring the
raw off-diagonal entries could also underflow or overflow.

We choose s = max |A_ij| for a nonzero finite matrix, run the existing
cyclic Jacobi sweeps on A/s, and rescale the resulting eigenvalues.
For an exact zero matrix the identity eigenvectors and zero eigenvalues
are retained. The absolute 1e-14 criterion on the normalized matrix is
now relative to its largest entry; the sweep budget remains 100.
The rotation uses the equivalent root
t = sign(δ) a_pq/(|δ| + hypot(δ,a_pq)), δ = (a_qq-a_pp)/2,
with t=1 for δ=0. This avoids squaring a large diagonal-gap ratio.
Cost remains O(n³) per sweep and O(n²) storage.

This matters in disconnected reversible models: the global unit mean
rate can be controlled by a fast component while a separate component's
entire transient matrix is uniformly slow. A three-state equal-frequency
chain with neighbor rate r has eigenvalues 0,-r,-3r. From its first
state at t=1/r, the third-state probability is
1/3 - exp(-1)/2 + exp(-3)/6, not the value produced by treating the
slow reduced matrix as diagonal. The native regression covers this
exact result at exchangeability scales 1e-18, 1e-100 and 1e-250, plus a
two-by-two symmetric eigenpair at common scales 1e-250 through 1e250.

The routine does not claim a high-relative-accuracy eigensolver for
arbitrarily ill-conditioned mixed-scale eigenvalues in the same component,
or a guarantee when the physical eigenvalues cannot be represented.

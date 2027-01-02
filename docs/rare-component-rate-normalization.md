# Unit-rate normalization in a rare reversible component

A common exchangeability scale cancels from Q. After forming bounded outgoing rates q, the standard mean is μ = Σ πᵢ (-qᵢᵢ). A rare connected component can produce a subnormal or unrepresentable μ even when qᵢⱼ/μ fits in binary64. For example, an isolated common state and an equally populated pair of rare states with frequency ε have q₁₂=q₂₁=ε, mean 2ε², and normalized rates 1/(2ε).

When μ is below the normal range, remove s=maxᵢ(-qᵢᵢ) from both sides. The relative mean is Σ πᵢ (-qᵢᵢ/s), and the normalized entries are (qᵢⱼ/s)/relative_mean. The quantities q were already bounded by common exchangeability scaling. The ordinary normal-mean path stays unchanged. This additional normalization is constant storage and O(n²) time including existing generator construction. An undefined zero-rate model and truly unrepresentable normalized outputs are not made meaningful by this scaling.

The native test independently checks the analytic unit mean and actual transition probabilities of disconnected rare pairs at ε=10⁻¹⁶⁰,10⁻²⁰⁰,10⁻²⁵⁰. At time ε the pair cross probability is (1-exp(-1))/2; the isolated common state remains fixed. These are numerical edge controls, not a claim of inference validity at such stationary frequencies.

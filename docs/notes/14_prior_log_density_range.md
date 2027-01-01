# Log-density range and dating priors

A Gaussian log density is -z^2/2 - log(sigma) - log(2 pi)/2 with
z=(x-mu)/sigma. A lognormal observation uses the same expression in log
coordinates and subtracts log(x) for its Jacobian. Do not form
x*sigma*sqrt(2 pi) or sigma^2 in physical scale; these products may be
unrepresentable long before the log density is. For opposite extreme
finite locations, scale the two terms separately only if their difference
overflowed. Multiply one standardized residual factor by 1/2 before the
second to preserve finite negative log densities near the exponent limit.
A true unrepresentable negative result is -infinity. This changes no prior
distribution, ordinary calibration semantics, or sampler Jacobian.

Independent Decimal controls compare extreme finite and subnormal positive
scales, very large opposite locations and ordinary probabilities; invalid
scale or location parameters reject explicitly.

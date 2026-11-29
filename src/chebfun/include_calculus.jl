# Files of the chebfun "calculus" group (see DESIGN.md 1b).
include("calculus/helpers.jl")
include("calculus/roots.jl")
include("calculus/sum.jl")
include("calculus/cumsum.jl")
include("calculus/diff.jl")
include("calculus/coeffs.jl")
include("calculus/norm.jl")
include("calculus/stats.jl")

export roots, cumsum, diff, sum, chebcoeffs, chebpoly, trigcoeffs, legcoeffs, jaccoeffs
export norm, normest, innerProduct, mean, std, var, cov, prod, cumprod, integral, quad

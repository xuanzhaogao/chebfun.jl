# Files of the chebfun "calculus" group (see DESIGN.md 1b).
include("calculus/helpers.jl")
include("calculus/roots.jl")
include("calculus/sum.jl")
include("calculus/cumsum.jl")
include("calculus/diff.jl")
include("calculus/coeffs.jl")
include("calculus/norm.jl")
include("calculus/stats.jl")
# Top-level chebfun-dependent functions (each file has its own exports):
include("calculus/top_polys.jl")      # chebpoly(n), legpoly, jacpoly, hermpoly, lagpoly, ultrapoly, trigpoly
include("calculus/top_lebesgue.jl")
include("calculus/top_fov.jl")
include("calculus/top_gridsample.jl")

export roots, cumsum, diff, sum, chebcoeffs, chebpoly, trigcoeffs, legcoeffs, jaccoeffs
export norm, normest, innerProduct, mean, std, var, cov, prod, cumprod, integral, quad

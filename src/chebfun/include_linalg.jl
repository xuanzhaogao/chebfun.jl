# Files of the linalg group of the chebfun component (DESIGN.md 1b): @chebfun
# qr, svd, null, orth, pinv, rank, cond, lu, inv, mldivide, mrdivide,
# subspace, gmres, interp1, spline, pchip, lagrange, vander and the top-level
# randnfun, smoothie, gpr, conformal, conformal2.
#
# (@chebfun/expm.m and eigs.m are help-text stubs pointing to the chebop
# methods; they are ported with chebop.)
include("../compat/extra_chebfun_linalg.jl")
include("linalg/common.jl")
include("linalg/qr.jl")
include("linalg/svd.jl")
include("linalg/lu.jl")
include("linalg/mldivide.jl")
include("linalg/inv.jl")
include("linalg/gmres.jl")
include("linalg/interp1.jl")
include("linalg/vander.jl")
include("linalg/randnfun.jl")
include("linalg/gpr.jl")
include("linalg/conformal.jl")

export qr, svd, svdvals, null, orth, pinv, rank, cond, lu, inv, subspace,
    mldivide, mrdivide, gmres, vander,
    chebfun_interp1, chebfun_spline, chebfun_pchip, chebfun_lagrange,
    randnfun, smoothie, gpr, conformal, conformal2

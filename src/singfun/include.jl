# Files of the singfun component (@singfun).
include("../compat/extra_singfun.jl")
include("singfun.jl")
include("exponents.jl")
include("arith.jl")
include("calculus.jl")
include("roots.jl")
include("coeffs.jl")
include("misc.jl")
include("plotData.jl")

export singfun, issmooth, singFun2SmoothFun, cancelExponents, simplifyExponents,
    extractBoundaryRoots, replaceBoundaryRoots, fracInt, innerProduct,
    minandmax, restrict, roots, chebcoeffs, legcoeffs, jaccoeffs, normest,
    flipud, fliplr, simplify, mrdivide, mldivide, uplus

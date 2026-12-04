# Files of the trigtech component (@trigtech).
include("core.jl")
include("feval.jl")
include("arith.jl")
include("calculus.jl")
include("misc.jl")

export trigtech, trigpts, roots, minandmax, restrict, circconv, innerProduct,
    trigcoeffs, chebcoeffs, legcoeffs, jaccoeffs, simplify, prolong, normest,
    isPeriodicTech, mrdivide, mldivide

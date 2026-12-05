# Files of the chebtech component (@chebtech, @chebtech1, @chebtech2).
include("transform_fallback.jl")
include("core.jl")
include("chebtech1.jl")
include("chebtech2.jl")
include("arith.jl")
include("calculus.jl")
include("roots.jl")
include("compose.jl")
include("misc.jl")

export chebtech1, roots, minandmax, restrict, simplify, innerProduct, fracInt, chebcoeffs,
    legcoeffs, jaccoeffs, trigcoeffs, poly, chebTcoeffs2chebUcoeffs,
    extractBoundaryRoots, mat2cell, cell2mat, horzcat, extractColumns, assignColumns,
    normest, ldivide, mrdivide, mldivide, uplus, fix, fliplr, flipud

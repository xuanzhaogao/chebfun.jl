# Files of the classicfun component (@fun, @onefun, @smoothfun, @classicfun,
# @bndfun, @unbndfun, @mapping).
include("mapping.jl")
include("fun.jl")
include("onefun.jl")
include("classicfun.jl")
include("bndfun.jl")
include("unbndfun.jl")

export unbndfun, classicfun_constructor, fun_constructor, onefun_constructor,
    smoothfun_constructor, changeMap, createMap, restrict, roots, minandmax,
    innerProduct, mldivide, mrdivide, fracInt, circconv, conv, poly, simplify,
    extractBoundaryRoots, fun_detectEdge, issing, issmooth, isunbnd, mat2cell,
    plotData, lval, rval

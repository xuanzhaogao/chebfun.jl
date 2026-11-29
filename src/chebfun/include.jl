# Files of the chebfun component (@chebfun).  The component is split among
# several porting groups; each group owns the files listed in its own
# include_<group>.jl (core, arith, calculus, linalg, approx, ode).
include("core.jl")
include("arith.jl")
include("calculus.jl")
for _g in ("core", "struct", "arith", "calculus", "linalg", "approx", "ode")
    _f = joinpath(@__DIR__, "include_$(_g).jl")
    isfile(_f) && include(_f)
end

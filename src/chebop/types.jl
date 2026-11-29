# Types of the chebop component.  The component is ported by two groups:
#   ad      : @adchebfun, @treeVar, @stringParser   -> types_ad.jl, include_ad.jl, src/chebop/ad/
#   chebop  : @chebop, @cheboppref (if not in linop), @chebfun ode/pde methods
#             -> types_chebop.jl, include_chebop.jl, src/chebop/chebop/ (+ src/chebfun/ode/)
isfile(joinpath(@__DIR__, "types_ad.jl")) && include("types_ad.jl")
isfile(joinpath(@__DIR__, "types_chebop.jl")) && include("types_chebop.jl")

# Files of the chebfun "arith" group (DESIGN.md, section 1b): pointwise
# arithmetic and elementary functions of @chebfun.
# SpecialFunctions exports a (deprecated) `airy(k, x)`; extend that function
# instead of defining a new `airy` (which would clash for `using Chebfun,
# SpecialFunctions`).  (Not imported in src/Chebfun.jl; see NOTES.)
# (airy is imported in src/Chebfun.jl)
include("../compat/extra_chebfun_arith.jl")
include("arith/common.jl")
include("arith/plus.jl")
include("arith/times.jl")
include("arith/rdivide.jl")
include("arith/power.jl")
include("arith/compose.jl")
include("arith/elementary.jl")
include("arith/abs.jl")
include("arith/rounding.jl")
include("arith/complex.jl")
include("arith/bessel.jl")
include("arith/ellip.jl")
include("arith/max.jl")
include("arith/logical.jl")
include("arith/misc.jl")

export compose, plus, minus, uminus, uplus, times, mtimes, rdivide, ldivide, power, mpower,
    realpow, realsqrt, reallog, pow2, nextpow2, fix, heaviside, atan2, atan2d, unwrap,
    airy, ellipj, ellipke, nchoosek, minandmax, cummax, cummin,
    and, or, not, eq, ne, lt, le, gt, ge

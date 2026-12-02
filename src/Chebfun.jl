"""
    Chebfun

A Julia port of the MATLAB Chebfun package (https://www.chebfun.org).
See DESIGN.md for the architecture and porting conventions.
"""
module Chebfun

using LinearAlgebra
using SparseArrays
using FFTW
using SpecialFunctions
using Random
using Printf
using Statistics
import RecipesBase

# Base / stdlib functions that components extend with methods for Chebfun
# types.  To extend a function not listed here, define it qualified, e.g.
# `Base.foo(f::ChebFun) = ...`.
import Base: +, -, *, /, \, ^, ==, <, >, <=, >=, &, |, !, xor,
    abs, abs2, sign, sqrt, cbrt, exp, expm1, log, log2, log10, log1p,
    sin, cos, tan, sec, csc, cot, asin, acos, atan, asec, acsc, acot,
    sinh, cosh, tanh, sech, csch, coth, asinh, acosh, atanh, asech, acsch, acoth,
    sind, cosd, tand, secd, cscd, cotd, asind, acosd, atand, asecd, acscd, acotd,
    sinpi, cospi, deg2rad, rad2deg, exp2, exp10,
    real, imag, conj, angle, adjoint, transpose, isreal, isempty, iszero, isequal,
    isfinite, isinf, isnan, length, size, ndims, sum, prod, cumsum, cumprod, diff,
    maximum, minimum, findmax, findmin, extrema, max, min, floor, ceil, round, trunc,
    mod, rem, hypot, show, display, copy, getindex, setindex!, lastindex, firstindex,
    vcat, hcat, cat, reverse, inv, zero, one, any, all, convert, eltype, axes,
    merge, fill, repeat, permutedims, vec, float, complex, union, intersect, setdiff,
    issubset, in, map, get, truncate, sort, unique, circshift, kron, cis, atan
import LinearAlgebra: norm, dot, cross, qr, svd, svdvals, eigen, eigvals, lu, rank,
    cond, det, tr, nullspace, pinv, normalize, opnorm, diag
import SpecialFunctions: gamma, erf, erfc, erfcx, erfinv, erfcinv, besselj, bessely,
    besseli, besselk, besselh, airy, airyai, airybi, beta, loggamma, ellipk, ellipe
import Statistics: mean, std, var, cov, median

# ----------------------------------------------------------- infrastructure --
include("compat/errors.jl")
include("compat/mstruct.jl")
include("compat/matlab.jl")
include("compat/fft.jl")
include("types_core.jl")
include("compat/ops.jl")
include("compat/broadcast.jl")
include("pref/chebfunpref.jl")

# ------------------------------------------------- component type files -----
# Each component may provide `types.jl` (struct definitions) which is
# included here, before any method files, so that signatures in any component
# can refer to any type.
const _COMPONENTS = [
    "toplevel",
    "odesolvers",
    "chebtech", "trigtech", "singfun", "classicfun", "deltafun",
    "chebfun", "linop", "chebop", "chebfun2", "chebfun3", "spherefun", "diskfun",
    "ballfun", "spin", "chebop2", "cheb", "plotting",
]
# The optional includes depend on which directories and files exist. Track
# those directory listings so adding a component invalidates the cache.
include_dependency(@__DIR__)
for _c in _COMPONENTS
    _dir = joinpath(@__DIR__, _c)
    isdir(_dir) || continue
    include_dependency(_dir)
    _f = joinpath(_dir, "types.jl")
    isfile(_f) && include(_f)
end

# --------------------------------------------------------- component code ---
# Each component directory has an `include.jl` listing its source files.
for _c in _COMPONENTS
    _f = joinpath(@__DIR__, _c, "include.jl")
    isfile(_f) && include(_f)
end

include("exports.jl")

function __init__()
    # FFTW plans hold raw pointers: never reuse ones cached during precompilation.
    empty!(_PLANCACHE)
    # Optional: route FFTs through another FFTW build (see src/compat/fft.jl),
    # e.g. an FFTW 3.3.8 sse2/avx build for bitwise agreement with MATLAB.
    lib = get(ENV, "CHEBFUN_FFTW_LIBRARY", "")
    isempty(lib) || use_fftw_library(lib)
end

end # module

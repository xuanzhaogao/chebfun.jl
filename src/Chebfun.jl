"""
    Chebfun

A Julia port of the MATLAB Chebfun package (https://www.chebfun.org).
See the contributor guide in docs/src/dev/architecture.md for porting conventions.
"""
module Chebfun

using LinearAlgebra
using SparseArrays
using FFTW
using SpecialFunctions
using Random
using Printf
using Statistics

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

# Component types are loaded before methods so signatures can refer to them.
include("linop/types.jl")
include("chebop/types.jl")
include("chebfun2/types.jl")
include("chebfun3/types.jl")
include("spherefun/types.jl")
include("diskfun/types.jl")
include("ballfun/types.jl")
include("spin/types.jl")
include("chebop2/types.jl")

# Component entry points, in dependency order.
include("toplevel/include.jl")
include("odesolvers/include.jl")
include("chebtech/include.jl")
include("trigtech/include.jl")
include("singfun/include.jl")
include("classicfun/include.jl")
include("deltafun/include.jl")
include("chebfun/include.jl")
include("linop/include.jl")
include("chebop/include.jl")
include("chebfun2/include.jl")
include("chebfun3/include.jl")
include("spherefun/include.jl")
include("diskfun/include.jl")
include("ballfun/include.jl")
include("spin/include.jl")
include("chebop2/include.jl")
include("cheb/include.jl")

include("plotting_api.jl")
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

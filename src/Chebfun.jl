"""
    Chebfun

A Julia port of the MATLAB Chebfun package (https://www.chebfun.org).
See the contributor guide in docs/src/dev/architecture.md for porting conventions.
"""
module Chebfun

# Dynamic MATLAB-style options and abstract piece storage can leave multiple
# applicable methods at a call site. Limit speculative inference there.
Base.Experimental.@max_methods 1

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

import ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries,
    ChebfunSpin
include("imports.jl")

include("toplevel/cheblogo.jl")
include("cheb/include.jl")
include("plotting_api.jl")
include("exports.jl")

function __init__()
    Core.setglobal!(Chebfun1D._ChebfunStrOps, :Chebfun, Chebfun)
    ChebfunOperators._stringParser_namespace[] = Chebfun
end

end # module Chebfun

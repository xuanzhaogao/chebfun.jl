"""ChebfunGeometries numerical components of Chebfun.jl."""
module ChebfunGeometries

# Dynamic MATLAB-style options and abstract piece storage can leave multiple
# applicable methods at a call site. Limit speculative inference there.
Base.Experimental.@max_methods 1

using LinearAlgebra
using SparseArrays
using FFTW
using PrecompileTools: @setup_workload, @compile_workload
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

include("imports.jl")

include("spherefun/types.jl")
include("diskfun/types.jl")
include("ballfun/types.jl")
include("spherefun/include.jl")
include("diskfun/include.jl")
include("ballfun/include.jl")
include("mixed_types.jl")
include("precompile.jl")

export ballfun, BallFun, ballfun_solharm, BallFunv, ballfunv, ballfunv_PT2ballfunv, BMCsvd,
    cart2pol, combine, DiskFun, diskfun, diskfun_coeffs2diskfun, diskfun_coeffs2vals,
    diskfun_harmonic, diskfun_helmholtz, diskfun_poisson, diskfun_pol2cartf, diskfun_vals2coeffs,
    DiskFunv, diskfunv, diskfunv_coeffs2diskfunv, diskfunv_coeffs2vals, diskfunv_vals2coeffs,
    extractPole, fastSphereEval, flipxy, gaussfilt, helmholtz, helmholtzdecomp,
    HelmholtzDecomposition, iscolat, poisson, projectOntoBMCI, projectOntoBMCII,
    projectOntoBMCIII, PTdecomposition, randnfundisk, randnfunsphere, rotate, SphereFun,
    spherefun, spherefun_coeffs2spherefun, spherefun_coeffs2vals, spherefun_helmholtz,
    spherefun_poisson, spherefun_sphf2cartf, spherefun_sphharm, spherefun_vals2coeffs,
    SphereFunv, spherefunv, spherefunv_coeffs2spherefunv, spherefunv_coeffs2vals,
    spherefunv_unormal, spherefunv_vals2coeffs, tangent, vort, vorticity

end # module ChebfunGeometries

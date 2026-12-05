"""ChebfunCore numerical components of Chebfun.jl."""
module ChebfunCore

# Dynamic MATLAB-style options and abstract piece storage can leave multiple
# applicable methods at a call site. Limit speculative inference there.
Base.Experimental.@max_methods 1

using LinearAlgebra
using SparseArrays
using FFTW
import Libdl
import FastGaussQuadrature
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

include("compat/errors.jl")
include("compat/mstruct.jl")
include("compat/matlab.jl")
include("compat/fft.jl")
include("compat/r2r.jl")
include("toplevel/basis_plans.jl")
include("types_core.jl")
include("compat/ops.jl")
include("compat/broadcast.jl")
include("pref/chebfunpref.jl")
include("operator_hooks.jl")
include("toplevel/include.jl")
include("chebtech/include.jl")
include("trigtech/include.jl")
include("chebtech/series.jl")
include("trigtech/series_transforms.jl")
include("trigtech/series.jl")
include("pref/approximation_options.jl")
include("chebtech/evaluation.jl")
include("chebtech/adaptive.jl")
include("chebtech/series_calculus.jl")
include("chebtech/series_arithmetic.jl")
include("chebtech/series_queries.jl")
include("trigtech/series_evaluation.jl")
include("trigtech/adaptive.jl")
include("trigtech/series_calculus.jl")
include("trigtech/series_queries.jl")
include("trigtech/series_arithmetic.jl")
include("precompile.jl")

export abstractQR, and, assignColumns, bary, barymat, baryWeights, besselroots,
    cancelExponents, cell2mat, cheb2jac, cheb2leg, cheb_error, cheb_warn, chebcoeffs,
    chebcoeffs2chebvals, chebcoeffs2legcoeffs, chebcoeffs2legvals,
    chebfun_dct, chebfun_dlt, chebfun_dst, chebfun_idct, chebfun_idlt, chebfun_idst,
    chebfun_inufft, chebfun_ndct, chebfun_nufft, chebfun_nufft2, chebfuneps, ChebfunError,
    ChebfunPref, chebfunpref, chebfunpref_factoryDefaultPrefs, chebfunpref_getFactoryDefaults,
    chebfunpref_mergeTechPrefs, chebfunpref_setDefaults, chebkind, chebpolyval, chebpolyvalm,
    ChebPref, chebpref_mergePrefStructs, chebpref_setDefaults, chebpts, chebpts3,
    chebTcoeffs2chebUcoeffs, ChebTech, ChebTech1, chebtech1, chebtech2, ChebTech2,
    chebvals2chebcoeffs, chebvals2chebvals, chebvals2legcoeffs, chebvals2legvals, circconv,
    compose, conv, ctranspose, cumsummat, diffbarytrig, diffmat, diffrow, dispData, domainCheck,
    eq, extractBoundaryRoots, extractColumns, eye, feval, fix, fliplr, flipud, fracInt,
    gammaratio, ge, gt, hermpts, horzcat, innerProduct, introw, ishappy, isPeriodicTech,
    jac2cheb, jac2jac, jaccoeffs, jacpts, lagpts, lastwarn, ldivide, le, leg2cheb, legcoeffs,
    legcoeffs2chebcoeffs, legcoeffs2chebvals, legcoeffs2legvals, legpts, legvals2chebcoeffs,
    legvals2chebvals, legvals2legcoeffs, lobpts, logical, lt, lval, mat2cell, minandmax, minus,
    mldivide, mpower, mrdivide, MStruct, mtimes, ne, nextpow2, normest, not, numel, OneFun, or,
    padeapprox, paduapts, plus, poly, polyfit, polyval, power, prolong, prz, prztrig, pswfpts,
    quad2d, radaupts, rdivide, repmat, restrict, reval, revaltrig, roots, rval, sample,
    sampleTest, seedRNG, simplify, SmoothFun, standardChop, times, trigBary, trigBaryWeights,
    trigcoeffs, trigpts, TrigTech, trigtech, ultra2ultra, ultracoeffs, ultrapts, uminus, uplus,
    VAeval, ValsCoeffs, VAorthog, VecOp, vscale, warning_off, warning_on

# Native series API. The grid and execution exports live with their definitions.
export Chebyshev1, Chebyshev2, FourierSeries, ApproximationOptions, ConstructionContext,
    ClenshawWorkspace, FourierWorkspace, approximate,
    from_values, from_coefficients, coefficients, samplevalues, ncoefficients, ncomponents,
    evaluate!, barycentric!, chop_index, resize_series

function __init__()
    _basis_init()
end

end # module ChebfunCore

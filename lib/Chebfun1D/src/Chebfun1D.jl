"""Chebfun1D numerical components of Chebfun.jl."""
module Chebfun1D

# Dynamic MATLAB-style options and abstract piece storage can leave multiple
# applicable methods at a call site. Limit speculative inference there.
Base.Experimental.@max_methods 1

# Use the original Chebfun generic even when a stdlib exports the same name.
function permute end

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

include("types.jl")
include("broadcast.jl")
include("operator_hooks.jl")
include("singfun/include.jl")
include("classicfun/include.jl")
include("deltafun/include.jl")
include("chebfun/include.jl")
include("toplevel/scribble.jl")
include("toplevel/pswf.jl")
include("toplevel/intmat.jl")
include("precompile.jl")

export Fun

export @chebvar, aaa, aaatrig, addBreaks, addBreaksAtRoots, anyDelta, arcLength, atan2, atan2d,
    blowup, BndFun, bndfun, cell2quasi, cf, changeMap, changeTech, cheb2cell, cheb2quasi,
    chebfun, ChebFun, chebfun2, chebfun2_outerProduct, chebfun_cell2quasi, chebfun_constructor,
    chebfun_getValuesAtBreakpoints, chebfun_interp1, chebfun_lagrange, chebfun_parseInputs,
    chebfun_pchip, chebfun_spline, chebfun_str2op, chebfun_tolUnion, chebfun_tolUnique,
    chebfun_update, chebfun_whichInterval, chebfunroot, chebmatrix, chebpade, chebpoly, chebtune,
    chebvar, ClassicFun, classicfun_constructor, conformal, conformal2, createMap, cummax,
    cummin, define, defineInterval, definePoint, deltafun, DeltaFun, deriv, dimCheck, dirac,
    disp, Domain, domain, domain_merge, domain_toDouble, ellipj, ellipke, find, fov, fracDiff,
    fred, fun_constructor, fun_detectEdge, functionalBlock_feval, functionalBlock_sum, fzero,
    getRootsForBreaks, gmres, gpr, gridsample, heaviside, hermpoly, hscale, integral, interp1,
    intmat, isdelta, isQuasi, issing, issmooth, isSubset, isunbnd, jacpoly, jump, lagpoly,
    lebesgue, legpoly, linop, Mapping, measure, minimax, nchoosek, newDomain, normal, null,
    num2cell, numColumns, onefun_constructor, operatorBlock_cumsum, operatorBlock_diff,
    operatorBlock_eye, operatorBlock_fred, operatorBlock_mult, operatorBlock_outer,
    operatorBlock_volt, operatorBlock_zeros, orth, overlap, permute, polyfitL1, pow2, pswf, quad,
    quasi2cheb, Quasimatrix, quasimatrix, randnfun, ratinterp, reallog, realpow, realsqrt, remez,
    removeDeltas, replaceBoundaryRoots, resampling, resetPointValues, residue, scribble,
    simplifyDeltas, simplifyExponents, sing, SingFun, singfun, singFun2SmoothFun,
    smoothfun_constructor, smoothie, sound, splitting, subsasgn, subspace, subsref,
    thresholdBreakpointValues, trigpade, trigpoly, trigratinterp, trigremez, tweakDomain,
    ultrapoly, unbndfun, UnbndFun, unwrap, vander, vertcat, volt, why

end # module Chebfun1D

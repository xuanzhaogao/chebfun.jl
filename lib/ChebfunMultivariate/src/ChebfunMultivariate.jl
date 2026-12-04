"""ChebfunMultivariate numerical components of Chebfun.jl."""
module ChebfunMultivariate

# Dynamic MATLAB-style options and abstract piece storage can leave multiple
# applicable methods at a call site. Limit speculative inference there.
Base.Experimental.@max_methods 1

# Use the original Chebfun generic even when a stdlib exports the same name.
function lyap end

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

import Chebfun1D
include("imports.jl")

include("chebfun2/types.jl")
include("chebfun3/types.jl")
include("chebop2/types.jl")
include("chebfun2/include.jl")
include("chebfun3/include.jl")
include("chebop2/include.jl")
include("toplevel/scribble2.jl")
include("precompile.jl")

export AdChebFun2, adchebfun2, biharm, biharmonic, cdr, chebcoeffs2, chebcoeffs3, ChebFun2,
    chebfun2, chebfun2_chebpts2, chebfun2_coeffs2vals, chebfun2_paduaVals2coeffs,
    chebfun2_poisson, chebfun2_vals2coeffs, chebfun2eps, chebfun2v, ChebFun2v,
    chebfun2v_coeffs2chebfun2v, chebfun2v_coeffs2vals, chebfun2v_vals2coeffs, chebfun3, ChebFun3,
    chebfun3_discreteHOSVD, chebfun3_myind2sub, chebfun3_outerProd, chebfun3eps, ChebFun3t,
    chebfun3t, chebfun3v, ChebFun3v, ChebOp2, chebop2, chebop2_adi, chebop2_adiShifts,
    chebop2_bartelsStewart, chebop2_checkBC, chebop2_constructBC, chebop2_createBC,
    chebop2_denseSolve, chebop2_discretize, chebop2_fadi, chebop2_laplace, chebop2_recoverCoeffs,
    chebop2_separableFormat, chebop2_setupLaplace, chebop2_truncate, chebpolyval2, chebpolyval3,
    chebpts2, chol, coeffs2, coeffs3, cumsum2, cumsum3, curl, dblquad, diffx, diffy, diffz,
    discriminant, divergence, divgrad, domainarea, domainvolume, ellipsoid, fevalm, fevalt,
    flipdim, fold, grad, gradient, hosvd, integral2, integral3, jacobian, lap, laplacian, max2,
    max3, mean2, mean3, min2, min3, minandmax2, minandmax2est, minandmax3, minandmax3est, ndf,
    normalizePivots, normalizeRowsAndCols, outerProd, pivots, pol2cart, poldec, potential,
    randnfun2, root, scribble2, SeparableApprox, set, singleSignTest, solvepde, sph2cart, sphere,
    squeeze, std2, std3, sum2, sum3, sumdisk, surfacearea, trace, tucker, txm, unfold, vertscale

export chebfun2_outerProduct

function __init__()
    Chebfun1D._chebfun_multivariate_factories[] = (; chebfun2, chebfun2_outerProduct)
    return nothing
end

end # module ChebfunMultivariate

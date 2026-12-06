"""ChebfunOperators numerical components of Chebfun.jl."""
module ChebfunOperators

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

import ChebfunCore, Chebfun1D
include("imports.jl")

include("linop/types.jl")
include("chebop/types.jl")
include("odesolvers/include.jl")
include("linop/trigdouble.jl")
include("linop/include.jl")
include("chebop/include.jl")
include("linop/include_ode.jl")
include("linop/ode/domain.jl")

function _chebop_registerValsDisc!()
    ChebfunCore._tech_valsdisc_factories[] = (chebcolloc1, chebcolloc2, TrigColloc)
    return nothing
end

include("precompile.jl")

export AbstractChebMatrix, adchebfun, ADChebfun, adchebfun_taylorTesting,
    adchebfun_taylorTestingBinary, adchebfun_testUnary, adchebfun_valueTesting,
    adchebfun_valueTestingBinary, addbc, addConstraint, addContinuity, addGivenJumpAt, append,
    atPoint, blockClasses, BlockCoeff, blockCoeff, BlockFunction, blockFunction, blockSizes,
    bvp4c, bvp5c, bvpget, bvpinit, bvpset, cellfun, ChebColloc, ChebColloc1, ChebColloc2,
    ChebDouble, chebdouble, chebfun_constructODEsol, chebfun_ode113, chebfun_ode15s,
    chebfun_ode45, chebfun_ode78, chebfun_ode89, chebfun_odesol, ChebMatrix, chebmatrix_identity,
    chebop, ChebOp, chebop_displayInfo, chebop_displayIVPinfo, chebop_vectorizeOp, cheboppref,
    ChebopPref, cheboppref_getFactoryDefaults, cheboppref_setDefaults, CoeffsDiscretization,
    coeffsDiscretization_sptoeplitz, deal, deflate, deflationFun, deriveContinuity,
    determineDiscretization, deval, dimensionValues, double, eig, eigs, equationPoints, expm,
    extractBlock, fitBCs, followpath, functionalBlock, FunctionalBlock, functionalBlock_dot,
    functionalBlock_eval, functionalBlock_inner, functionalBlock_jump, functionalBlock_jumpAt,
    functionalBlock_zero, functionPoints, getBCType, getConstraints, getDiffOrder, getElement,
    getIsNotDiffOrInt, getProjOrder, hasbc, instantiate, isFactored, isFunVariable, islinear,
    isLinear, LinBlock, linBlock, linearize, LinOp, linop_primitiveFunctionals,
    linop_primitiveOperators, linopAdjoint, linopConstraint, LinopConstraint, linsolve, mat2fun,
    mat2poly, matrix, minres, nargin, norms, numjac, numVars, ode113, ode15s, ode23, ode23t,
    ode45, ode78, ode89, odeget, odeset, OpDiscretization, OperatorBlock, operatorBlock,
    operatorBlock_compose, parseBC, partition, pcg, pde15s, pde23t, pdeset, pdeSolve, polyeigs,
    quantumstates, returnTech, seed, solvebvp, solvebvpLinear, solveivp, stringParser,
    stringParser_anon2fun, stringParser_parSimp, stringParser_str2anon, stringParser_str2fun,
    svds, testConvergence, toCoeff, toFunction, toFunctionIn, toFunctionOut, toValues, TreeVar,
    treeVar, treeVar_printTree, treeVar_sortConditions, treeVar_toFirstOrder, trigcolloc,
    TrigColloc, TrigDouble, trigdouble, trigspec, TrigSpec, trigspec_diffmat, trigspec_multmat,
    UltraS, ultraS, ultraS_convertmat, ultraS_diffmat, ultraS_multmat, ultraS_spconvert,
    ultraS_sphankel, ValsDiscretization, valsDiscretization_points, wronskian

export chebcolloc1, chebcolloc2, chebmatrix, linop, operatorBlock_outer, operatorBlock_mult,
    operatorBlock_cumsum, operatorBlock_diff, operatorBlock_eye, functionalBlock_feval,
    operatorBlock_fred, functionalBlock_sum, operatorBlock_volt, operatorBlock_zeros

function __init__()
    _chebop_registerValsDisc!()
    Chebfun1D._chebfun_operator_factories[] = (;
        chebmatrix, linop, operatorBlock_outer, operatorBlock_mult, operatorBlock_cumsum,
        operatorBlock_diff, operatorBlock_eye, functionalBlock_feval, operatorBlock_fred,
        functionalBlock_sum, operatorBlock_volt, operatorBlock_zeros)
    return nothing
end

end # module ChebfunOperators

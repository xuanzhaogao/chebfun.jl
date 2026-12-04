# Files of the linop component: @linBlock, @operatorBlock, @functionalBlock,
# @blockFunction, @blockCoeff, @chebmatrix, @linop, @linopConstraint,
# @opDiscretization, @valsDiscretization, @chebcolloc, @chebcolloc1,
# @chebcolloc2, @trigcolloc, @coeffsDiscretization, @ultraS, @trigspec,
# @chebdouble (and @cheboppref, which the linop methods need).
include("cheboppref.jl")
include("linblock.jl")
include("blockfunction.jl")
include("blockcoeff.jl")
include("chebmatrix.jl")
include("linopconstraint.jl")
include("linop.jl")
include("opdiscretization.jl")
include("valsdiscretization.jl")
include("valsdiscretization_uplus.jl")
include("coeffsdiscretization.jl")
include("eigs.jl")
include("linopadjoint.jl")
include("chebdouble.jl")

export eigs, expm, svds, linopAdjoint, polyeigs, wronskian, chebdouble, double
export pde15s, pde23t, deflationFun

export LinBlock, OperatorBlock, FunctionalBlock, BlockFunction, BlockCoeff,
    AbstractChebMatrix, ChebMatrix, LinOp, LinopConstraint, OpDiscretization,
    ValsDiscretization, CoeffsDiscretization, ChebColloc, ChebColloc1, ChebColloc2,
    TrigColloc, UltraS, TrigSpec, ChebDouble, ChebopPref
export cheboppref, cheboppref_setDefaults, cheboppref_getFactoryDefaults
export linBlock, operatorBlock, functionalBlock, blockFunction, blockCoeff, toFunction, toCoeff
export operatorBlock_compose, operatorBlock_cumsum, operatorBlock_diff, operatorBlock_eye,
    operatorBlock_fred, operatorBlock_mult, operatorBlock_outer, operatorBlock_volt,
    operatorBlock_zeros
export functionalBlock_dot, functionalBlock_eval, functionalBlock_jump,
    functionalBlock_jumpAt, functionalBlock_feval, functionalBlock_inner, functionalBlock_sum,
    functionalBlock_zero
export chebmatrix, blockSizes, blockClasses, isFunVariable, cellfun, num2cell, atPoint,
    chebmatrix_identity, matrix, norms, deal, horzcat, vertcat, getDiffOrder, getIsNotDiffOrInt
export linop, linopConstraint, append, linop_primitiveOperators, linop_primitiveFunctionals,
    addbc, addConstraint, addContinuity, deriveContinuity, getProjOrder, fitBCs, linsolve,
    mldivide, addGivenJumpAt
export chebcolloc1, chebcolloc2, trigcolloc, ultraS, trigspec, mat2fun, mat2poly, partition,
    testConvergence, getConstraints, toFunctionIn, toFunctionOut, toValues, equationPoints,
    functionPoints, dimensionValues, instantiate, extractBlock, isFactored, returnTech,
    ultraS_convertmat, ultraS_diffmat, ultraS_multmat, ultraS_spconvert, ultraS_sphankel,
    trigspec_diffmat, trigspec_multmat, coeffsDiscretization_sptoeplitz,
    valsDiscretization_points

# Type definitions of the linop component (ports of @linBlock,
# @operatorBlock, @functionalBlock, @blockFunction, @blockCoeff, @chebmatrix,
# @linop, @linopConstraint, @opDiscretization and its subclasses, @chebdouble,
# and @cheboppref).  Included before all component code (see src/Chebfun.jl),
# so that other components can refer to these types.

# ------------------------------------------------------------------ linBlock --
"""
    LinBlock

Abstract linear operator on a single function (port of the abstract class
@linBlock): an unevaluated stack of algebraic steps on predefined building
blocks plus the differential order.  Concrete subtypes: `OperatorBlock`
(function -> function) and `FunctionalBlock` (function -> scalar).

Fields: `domain`, `stack` (a function `z -> ...` evaluated with a
discretization, `BlockFunction` or `BlockCoeff` object `z`), `diffOrder`,
`iszero`, `isNotDiffOrInt`.
"""
abstract type LinBlock end

"""
    OperatorBlock

Port of @operatorBlock: linear map of function to function.  Construct with
`operatorBlock(domain)` or the static constructors `operatorBlock_diff`,
`operatorBlock_mult`, `operatorBlock_eye`, ...
"""
mutable struct OperatorBlock <: LinBlock
    domain::Vector{Float64}
    stack::Any
    diffOrder::Int
    iszero::Bool
    isNotDiffOrInt::Bool
end

"""
    FunctionalBlock

Port of @functionalBlock: linear map of function to scalar.  Construct with
`functionalBlock(domain)` or the static constructors `functionalBlock_feval`,
`functionalBlock_sum`, `functionalBlock_inner`, ...
"""
mutable struct FunctionalBlock <: LinBlock
    domain::Vector{Float64}
    stack::Any
    diffOrder::Int
    iszero::Bool
    isNotDiffOrInt::Bool
end

# ------------------------------------------------ blockFunction / blockCoeff --
"""
    BlockFunction

Port of @blockFunction: evaluates the stack of a LinBlock into a callable
function `func` that is applied to CHEBFUN objects.
"""
mutable struct BlockFunction
    func::Any
    domain::Vector{Float64}
end

"""
    BlockCoeff

Port of @blockCoeff: evaluates the stack of a LinBlock into the coefficient
CHEBFUNs of the (descending) powers of the derivative (`coeffs`, a Vector of
CHEBFUNs).
"""
mutable struct BlockCoeff
    coeffs::Vector{Any}
    domain::Vector{Float64}
    pref::Any
end

# ---------------------------------------------------------------- chebmatrix --
"""
    AbstractChebMatrix

Supertype of `ChebMatrix` and its MATLAB subclass `LinOp`.  Methods of the
MATLAB @chebmatrix class are defined on `AbstractChebMatrix`.
"""
abstract type AbstractChebMatrix end

"""
    ChebMatrix

Port of @chebmatrix: compound matrix of operators, functionals, CHEBFUNs and
scalars.  Fields: `blocks` (a `Matrix{Any}`, the MATLAB cell array) and
`domain` (union of the breakpoints of the blocks).  The dependent properties
`diffOrder`, `isNotDiffOrInt` (and the method-properties `iszero`,
`isFunVariable`) are available with `A.name`.  Construct with
`chebmatrix(data[, dom])` or by concatenation `[A B; C D]`.
"""
mutable struct ChebMatrix <: AbstractChebMatrix
    blocks::Matrix{Any}
    domain::Vector{Float64}
end
ChebMatrix() = ChebMatrix(Matrix{Any}(undef, 0, 0), Float64[])

"""
    LinopConstraint

Port of @linopConstraint: `functional` (a ChebMatrix of vertically
concatenated functional rows; empty ChebMatrix if there are no constraints)
and `values` (a column vector of the same length).  The constraint is
`functional * u = values`.
"""
mutable struct LinopConstraint
    functional::Any
    values::Any
end
LinopConstraint() = LinopConstraint(ChebMatrix(), Float64[])

"""
    LinOp

Port of @linop (a subclass of @chebmatrix): a ChebMatrix plus side
constraints `constraint` and continuity conditions `continuity` (both
`LinopConstraint`), and `hasGivenJumpsAt`.  Construct with `linop(A)`.
"""
mutable struct LinOp <: AbstractChebMatrix
    blocks::Matrix{Any}
    domain::Vector{Float64}
    constraint::LinopConstraint
    continuity::LinopConstraint
    hasGivenJumpsAt::Vector{Float64}
end

# ------------------------------------------------------- opDiscretization ----
"""
    OpDiscretization

Abstract discretization of a linear operator (port of @opDiscretization).
Fields common to all subtypes: `source` (the linop/chebmatrix/block to be
discretized), `domain`, `dimension` (one length per subinterval), `dimAdjust`
(size of the input space relative to `dimension`), `projOrder` (projection
order for rectangularizing).
"""
abstract type OpDiscretization end

"""Port of @valsDiscretization (value-based collocation discretizations)."""
abstract type ValsDiscretization <: OpDiscretization end

"""Port of @chebcolloc (Chebyshev collocation discretizations)."""
abstract type ChebColloc <: ValsDiscretization end

"""Port of @coeffsDiscretization (coefficient-based discretizations)."""
abstract type CoeffsDiscretization <: OpDiscretization end

"""
    ChebColloc1

Port of @chebcolloc1: collocation on Chebyshev points of the 1st kind.
Construct with `chebcolloc1(source[, dimension[, domain]])`.
"""
mutable struct ChebColloc1 <: ChebColloc
    source::Any
    domain::Vector{Float64}
    dimension::Vector{Int}
    dimAdjust::Any
    projOrder::Any
    mldivideData::Any
end

"""
    ChebColloc2

Port of @chebcolloc2: collocation on Chebyshev points of the 2nd kind.
Construct with `chebcolloc2(source[, dimension[, domain]])`.
"""
mutable struct ChebColloc2 <: ChebColloc
    source::Any
    domain::Vector{Float64}
    dimension::Vector{Int}
    dimAdjust::Any
    projOrder::Any
    mldivideData::Any
end

"""
    TrigColloc

Port of @trigcolloc: collocation on equispaced (Fourier) points for periodic
problems.  Construct with `trigcolloc(source[, dimension[, domain]])` or
`TrigColloc(source[, dimension[, domain]])`.
"""
mutable struct TrigColloc <: ValsDiscretization
    source::Any
    domain::Vector{Float64}
    dimension::Vector{Int}
    dimAdjust::Any
    projOrder::Any
    mldivideData::Any
end

"""
    UltraS

Port of @ultraS: the ultraspherical spectral method (Olver & Townsend).
Construct with `ultraS(source[, dimension[, domain]])`.
"""
mutable struct UltraS <: CoeffsDiscretization
    source::Any
    domain::Vector{Float64}
    dimension::Vector{Int}
    dimAdjust::Any
    projOrder::Any
    coeffs::Any
    outputSpace::Any
end

"""
    TrigSpec

Port of @trigspec: the Fourier spectral method for periodic problems.
Construct with `trigspec(source[, dimension[, domain]])`.
"""
mutable struct TrigSpec <: CoeffsDiscretization
    source::Any
    domain::Vector{Float64}
    dimension::Vector{Int}
    dimAdjust::Any
    projOrder::Any
    coeffs::Any
    outputSpace::Any
end

# ---------------------------------------------------------------- chebdouble --
"""
    ChebDouble

Port of @chebdouble (a worker class for PDE15S): values of a function on a
Chebyshev grid with `domain` and `diffOrder`.  Construct with
`chebdouble(vals[, dom])`.
"""
mutable struct ChebDouble
    values::Any
    domain::Vector{Float64}
    diffOrder::Int
end

# ---------------------------------------------------------------- cheboppref --
"""
    ChebopPref

Port of @cheboppref: preferences for CHEBOP/LINOP solvers (`bvpTol`, `domain`,
`discretization`, `scale`, `damping`, `display`, `happinessCheck`,
`ivpAbsTol`, `ivpRelTol`, `ivpRestartSolver`, `ivpSolver`, `lambdaMin`,
`maxDimension`, `maxIter`, `minDimension`, `plotting`, `vectorize`).
Construct with `cheboppref()`.
"""
mutable struct ChebopPref <: ChebPref
    prefList::MStruct
end

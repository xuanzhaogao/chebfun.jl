# Port of @chebop/mtimes.m, plus.m, minus.m, times.m, rdivide.m, mrdivide.m,
# uminus.m, uplus.m, and.m, eye.m, ctranspose.m and adjoint.m.

# MATLAB builds the new operators with EVAL of a string; here closures with
# the same number of arguments are built (see _chebop_withnargs).  The
# OPSHOW field (a string for display) is set to a description.

_chebop_opShowString(N::ChebOp) = N.opShow isa AbstractString ? N.opShow : "N.op"

"""
    C = mtimes(A, B)    /  A * B

Port of CHEBOP/MTIMES: `N * u` applies the CHEBOP `N` to the CHEBFUN or
CHEBMATRIX `u` (same as `N(u)`); `a * N` (or `N * a`) with a scalar `a`
scales the operator.  CHEBOP * CHEBOP (composition) is not supported.
"""
mtimes(A::ChebOp, B::Union{ChebFun,Quasimatrix}) = feval(A, B)
mtimes(A::ChebOp, B::AbstractChebMatrix) = feval(A, B)
mtimes(A::ChebOp, B::Number) = mtimes(B, A)
mtimes(A::ChebOp, B::AbstractArray{<:Number}) = mtimes(B, A)
function mtimes(A::Union{Number,AbstractArray{<:Number}}, B::ChebOp)
    if !(A isa Number) && length(A) != 1
        cheb_error("CHEBFUN:CHEBOP:mtimes:nonScalar",
                   "CHEBOP * DOUBLE multiplication is defined only for scalars.")
    end
    a = A isa Number ? A : A[1]
    C = copy(B)
    op = C.op
    C.opShow = string(a) * "*(" * _chebop_opShowString(B) * ")"
    C.op = _chebop_withnargs(_chebop_nargin(op), (args...) -> a * op(args...))
    return C
end
mtimes(A::Union{ChebFun,Quasimatrix}, B::ChebOp) =
    cheb_error("CHEBFUN:CHEBOP:mtimes:invalid", "Operation is undefined.")
mtimes(A::AbstractChebMatrix, B::ChebOp) =
    cheb_error("CHEBFUN:CHEBOP:mtimes:notSupported2",
               "$(typeof(A)) * $(typeof(B)) multiplication is not supported.")
mtimes(A::ChebOp, B::ChebOp) =
    cheb_error("CHEBFUN:CHEBOP:mtimes:notSupported1", "CHEBOP composition is not supported.")

Base.:*(A::ChebOp, B::Union{ChebFun,Quasimatrix}) = mtimes(A, B)
Base.:*(A::ChebOp, B::AbstractChebMatrix) = mtimes(A, B)
Base.:*(A::ChebOp, B::Number) = mtimes(A, B)
Base.:*(A::Number, B::ChebOp) = mtimes(A, B)
Base.:*(A::Union{ChebFun,Quasimatrix}, B::ChebOp) = mtimes(A, B)
Base.:*(A::AbstractChebMatrix, B::ChebOp) = mtimes(A, B)
Base.:*(A::ChebOp, B::ChebOp) = mtimes(A, B)

"""
    C = plus(A, B)    /  A + B

Port of CHEBOP/PLUS: the sum of two CHEBOPs.  Only one of them may have
boundary conditions; the result takes them over.
"""
function plus(A::ChebOp, B::ChebOp, p = "+")
    if hasbc(A) && hasbc(B)
        cheb_error("CHEBFUN:CHEBOP:plus:bcs",
                   "Only one input may have boundary conditions in CHEBOP + CHEBOP.")
    end
    # Need to know which one we'll start with and make sure that the opShow
    # takes the right order:
    if hasbc(A)
        C = A
        A = B
        flip = true
    else
        C = B
        flip = false
    end
    C = copy(C)
    opC = C.op
    opA = A.op
    if flip
        C.opShow = _chebop_opShowString(C) * " " * p * " " * _chebop_opShowString(A)
    else
        C.opShow = _chebop_opShowString(A) * " " * p * " " * _chebop_opShowString(C)
    end
    C.op = _chebop_withnargs(_chebop_nargin(opC), (args...) -> opC(args...) + opA(args...))
    return C
end

"""
    C = minus(A, B)    /  A - B

Port of CHEBOP/MINUS: `plus(A, uminus(B))`.
"""
minus(A::ChebOp, B::ChebOp) = plus(A, uminus(B), "")

Base.:+(A::ChebOp, B::ChebOp) = plus(A, B)
Base.:-(A::ChebOp, B::ChebOp) = minus(A, B)

"""
    A = uminus(A)    /  -A

Port of CHEBOP/UMINUS: negate the operator (boundary conditions unchanged).
"""
function uminus(A::ChebOp)
    if _isemptyval(A.op)
        return A
    end
    A = copy(A)
    op = A.op
    A.opShow = "-(" * _chebop_opShowString(A) * ")"
    A.op = _chebop_withnargs(_chebop_nargin(op), (args...) -> -op(args...))
    return A
end
Base.:-(A::ChebOp) = uminus(A)

"""Port of CHEBOP/UPLUS."""
uplus(A::ChebOp) = A
Base.:+(A::ChebOp) = A

"""
    C = times(A, B)    /  A .* B

Port of CHEBOP/TIMES: only multiplication by scalars is supported.
"""
times(A::ChebOp, B::Number) = mtimes(A, B)
times(A::Number, B::ChebOp) = mtimes(A, B)
times(A::ChebOp, B::ChebOp) = cheb_error("CHEBOP:TIMES:NotSupported",
                                         "$(typeof(A)).*$(typeof(B)) is not supported.")

"""
    C = rdivide(A, b)    /  A ./ b

Port of CHEBOP/RDIVIDE: division by a scalar.
"""
rdivide(A::ChebOp, B::Number) = mtimes(A, 1 ./ B)
rdivide(A::ChebOp, B::ChebOp) = cheb_error("CHEBOP:RDIVIDE:NotSupported",
                                           "$(typeof(A))./$(typeof(B)) is not supported.")

"""
    C = mrdivide(A, b)    /  A / b

Port of CHEBOP/MRDIVIDE: division by a scalar.
"""
mrdivide(A::ChebOp, B::Number) = mtimes(A, 1 ./ B)
Base.:/(A::ChebOp, B::Number) = mrdivide(A, B)

chebbroadcastable(::Type{ChebOp}) = true
Base.BroadcastStyle(::Type{ChebOp}) = ChebStyle()
Base.broadcastable(N::ChebOp) = N

"""
    N = and(N, bc)    /  N & bc

Port of CHEBOP/AND: set the boundary conditions `N.bc = bc` (of a copy).
"""
function and(N::ChebOp, bc)
    N = copy(N)
    N.bc = bc
    return N
end
Base.:&(N::ChebOp, bc) = and(N, bc)

"""
    I = eye(A::ChebOp)

Port of CHEBOP/EYE: the identity operator on the domain of the CHEBOP `A`,
with the same number of variables (`u -> u`, `(x, u) -> u`,
`(x, u, v) -> [u; v]`, ...).
"""
function eye(A::ChebOp)
    if isempty(A)
        return chebop(u -> u)
    end
    I = chebop(A.domain)
    n = nargin(A)
    if n == 0
        n = 1   # Default to u?
    end
    if n == 1
        I.op = u -> u
    elseif n == 2
        I.op = (x, u) -> u
    else
        I.op = _chebop_withnargs(n, (args...) -> vcat(args[2:end]...))
    end
    return I
end

"""
    Nstar = ctranspose(N)   /  N'

Port of CHEBOP/CTRANSPOSE: the adjoint of a linear CHEBOP (see `adjoint`).
"""
ctranspose(N::ChebOp) = adjoint(N)

"""
    Nstar = adjoint(N[, u])

Port of CHEBOP/ADJOINT: the adjoint of the linearization of `N` (around `u`,
default `0*N.init`) together with the adjoint boundary conditions (computed
by LINOPADJOINT).
"""
function Base.adjoint(N::ChebOp, u = _chebop_zeroinit(N))
    # Linearize N:
    L = linearize(N, u)

    # Get the order of the operator:
    n = maximum(L.diffOrder)

    # If L is a multiplication operator, the adjoint is the conjugate:
    if n == 0
        return N
    end

    # Compute the adjoint operator and adjoint boundary conditions:
    Lstar, op, bcOpL, bcOpR, bcOpM = linopAdjoint(L, getBCType(N))

    # Create CHEBOP of the adjoint:
    Nstar = chebop(Lstar.domain)
    # (MATLAB builds op = @(x, v1, ..., vm) with one argument per row of L;
    # make sure the Julia function has that many arguments.)
    Nstar.op = _chebop_withnargs(size(L, 1) + 1, op)
    Nstar.lbc = bcOpL
    Nstar.rbc = bcOpR
    Nstar.bc = bcOpM
    return Nstar
end

_chebop_zeroinit(N::ChebOp) = _isemptyval(N.init) ? nothing : 0 * N.init

# Port of @chebop2/plus.m, minus.m, uminus.m, uplus.m, mtimes.m and rank.m.

"""
    N = plus(N1::ChebOp2, N2::ChebOp2)      (N1 + N2)

Plus for CHEBOP2 (port of @chebop2/plus.m): the coefficient matrices (or
cell arrays of variable coefficients) are added.  Boundary conditions are
not added together; they are ignored (with a warning).
"""
function plus(N1::ChebOp2, N2::ChebOp2)
    N1 = copy(N1)
    N2 = copy(N2)
    # Check domains are the same.  (MATLAB compares N1.domain with itself.)
    d1 = getfield(N1, :domain)
    if d1 !== nothing && all(d1 .!= d1)
        cheb_error("CHEBFUN:CHEBOP2:plus:domain", "Domains of operators must be identical.")
    end

    # Plus the coefficient matrices together.
    A = getfield(N1, :coeffs)
    B = getfield(N2, :coeffs)

    # PLUS the coefficient cellarrays or matrices together:
    local C
    if _chebop2_iscell(A) && _chebop2_iscell(B)
        nr = max(size(A, 1), size(B, 1))
        nc = max(size(A, 2), size(B, 2))
        B = _chebop2_padcell(B, nr, nc)
        A = _chebop2_padcell(A, nr, nc)
        C = Matrix{Any}(nothing, nr, nc)
        for jj in 1:nr
            for kk in 1:nc
                if _chebop2_isempty(B[jj, kk])
                    C[jj, kk] = A[jj, kk]
                elseif _chebop2_isempty(A[jj, kk])
                    C[jj, kk] = B[jj, kk]
                else
                    C[jj, kk] = A[jj, kk] + B[jj, kk]
                end
            end
        end

    elseif _chebop2_iscell(A)
        BB = Matrix{Any}(nothing, size(B, 2), size(B, 1))
        for jj in 1:size(B, 1)
            for kk in 1:size(B, 2)
                BB[kk, jj] = B[jj, kk]
            end
        end
        setfield!(N2, :coeffs, BB)
        return plus(N1, N2)

    elseif _chebop2_iscell(B)
        AA = Matrix{Any}(nothing, size(A, 2), size(A, 1))
        for jj in 1:size(A, 1)
            for kk in 1:size(A, 2)
                AA[kk, jj] = A[jj, kk]
            end
        end
        setfield!(N1, :coeffs, AA)
        return plus(N1, N2)

    else
        nr = max(size(A, 1), size(B, 1))
        nc = max(size(A, 2), size(B, 2))
        T = promote_type(eltype(A), eltype(B))
        A2 = zeros(T, nr, nc)
        A2[1:size(A, 1), 1:size(A, 2)] = A
        B2 = zeros(T, nr, nc)
        B2[1:size(B, 1), 1:size(B, 2)] = B
        C = A2 + B2
    end

    # Loop over to remove empty cells (replace with zeros).  (MATLAB uses
    # brace indexing here, which errors for numeric C; the loop only makes
    # sense for cell arrays.)
    if _chebop2_iscell(C)
        for jj in 1:size(C, 1)
            for kk in 1:size(C, 2)
                if _chebop2_isempty(C[jj, kk])
                    C[jj, kk] = 0
                end
            end
        end
    end

    # Do not add boundary conditions together. Ignore them.
    for M in (N1, N2)
        if !_chebop2_isempty(getfield(M, :lbc)) || !_chebop2_isempty(getfield(M, :rbc)) ||
           !_chebop2_isempty(getfield(M, :ubc)) || !_chebop2_isempty(getfield(M, :dbc))
            cheb_warn("CHEBFUN:CHEBOP2:plus:ignoredBCs", "BCs were ignored.")
            setfield!(M, :lbc, nothing)
            setfield!(M, :rbc, nothing)
            setfield!(M, :ubc, nothing)
            setfield!(M, :dbc, nothing)
        end
    end

    # Assign to output:
    setfield!(N1, :coeffs, C)
    setfield!(N1, :xorder, max(getfield(N1, :xorder), getfield(N2, :xorder)))
    setfield!(N1, :yorder, max(getfield(N1, :yorder), getfield(N2, :yorder)))
    # Plus the ops together:
    op1 = getfield(N1, :op)
    op2 = getfield(N2, :op)
    setfield!(N1, :op, u -> op1(u) + op2(u))
    return N1
end

# MATLAB C{nr, nc} = [] growth of a cell array (new entries are []).
function _chebop2_padcell(C, nr, nc)
    D = Matrix{Any}(nothing, nr, nc)
    D[1:size(C, 1), 1:size(C, 2)] = C
    return D
end

"""
    N = minus(N1::ChebOp2, N2::ChebOp2)      (N1 - N2)

Minus for CHEBOP2 objects: `plus(N1, uminus(N2))`.
"""
minus(N1::ChebOp2, N2::ChebOp2) = plus(N1, uminus(N2))

"""
    N = uminus(N::ChebOp2)      (-N)

Unary minus for CHEBOP2 objects: negates the coefficients (boundary
conditions are not negated).
"""
function uminus(N::ChebOp2)
    N = copy(N)
    # Negate all the variables coefficients:
    A = getfield(N, :coeffs)
    if _chebop2_iscell(A)
        A = copy(A)
        for jj in 1:size(A, 1)
            for kk in 1:size(A, 2)
                A[jj, kk] = _chebop2_isempty(A[jj, kk]) ? A[jj, kk] : -A[jj, kk]
            end
        end
    else
        A = -A
    end

    # Do not negate the BCs:
    if !_chebop2_isempty(getfield(N, :lbc)) || !_chebop2_isempty(getfield(N, :rbc)) ||
       !_chebop2_isempty(getfield(N, :ubc)) || !_chebop2_isempty(getfield(N, :dbc))
        cheb_warn("CHEBFUN:CHEBOP2:unimus:BCs", "Operator has BCs. These were not negated.")
    end

    # Update the properties of the CHEBOP2:
    setfield!(N, :coeffs, A)
    op = getfield(N, :op)
    setfield!(N, :op, u -> -op(u))
    return N
end

"""uplus(N::ChebOp2): unary plus for CHEBOP2 objects (returns N)."""
uplus(N::ChebOp2) = N

Base.:+(N1::ChebOp2, N2::ChebOp2) = plus(N1, N2)
Base.:-(N1::ChebOp2, N2::ChebOp2) = minus(N1, N2)
Base.:-(N::ChebOp2) = uminus(N)
Base.:+(N::ChebOp2) = uplus(N)

"""
    v = mtimes(N::ChebOp2, u::ChebFun2)      (N * u)
    N = mtimes(N::ChebOp2, c::Number)        (N * c, c * N)

Forward application of a CHEBOP2 object to the CHEBFUN2 `u` (N evaluated
at u), or multiplication of the operator by a scalar (port of
@chebop2/mtimes.m).
"""
function mtimes(N::ChebOp2, u::SeparableApprox)
    op = getfield(N, :op)
    nargs = _chebop2_nargin(op)
    if nargs == 1
        return op(u)
    elseif nargs == 3
        x = chebfun2((x, y) -> x, getfield(N, :domain))
        y = chebfun2((x, y) -> y, getfield(N, :domain))
        return op(x, y, u)
    else
        cheb_error("CHEBFUN:CHEBOP2:mtimes:oparguments",
                   "Unknown number of arguments to differential operator.")
    end
end

function mtimes(N::ChebOp2, u::Number)
    N = copy(N)
    A = getfield(N, :coeffs)
    # (MATLAB computes u*N.coeffs, which errors for cell arrays; here each
    # entry of a cell array is multiplied.)
    if _chebop2_iscell(A)
        setfield!(N, :coeffs, Matrix{Any}([_chebop2_isempty(a) ? a : u * a for a in A]))
    else
        setfield!(N, :coeffs, u * A)
    end
    op = getfield(N, :op)
    setfield!(N, :op, v -> u * op(v))
    return N
end
mtimes(u::Number, N::ChebOp2) = mtimes(N, u)
# (Other arguments: MATLAB's error CHEBFUN:CHEBOP2:mtimes:badInput, "Can only
# times a CHEBOP2 by a double or forward apply to a CHEBFUN2." -- a
# MethodError here.)

Base.:*(N::ChebOp2, u::Union{Number,SeparableApprox}) = mtimes(N, u)
Base.:*(u::Number, N::ChebOp2) = mtimes(u, N)

"""
    r = rank(N::ChebOp2)

Rank of the partial differential operator (port of @chebop2/rank.m): the
rank of the constant coefficient matrix, or the splitting rank of a
variable coefficient operator.
"""
function rank(N::ChebOp2)
    A = getfield(N, :coeffs)
    if _chebop2_iscell(A)
        if !_chebop2_isempty(getfield(N, :S))
            return size(getfield(N, :S), 1)
        else
            # attempt to compute it:
            U, S, V = chebop2_separableFormat(N)
            return size(S, 1)
        end
    else
        return mrank(A)
    end
end

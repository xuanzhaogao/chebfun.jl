# Port of @chebop2/discretize.m (static method chebop2.discretize).

"""
    CC, rhs, bb, gg, Px, Py, xsplit, ysplit = chebop2_discretize(N, f, m, n, flag = 0)

Discretize the CHEBOP2 `N` with forcing term `f` (a CHEBFUN2) on an m x n
grid of coefficients (port of the static method chebop2.discretize).  The
problem is converted to the form `sum_i kron(A_i, B_i)` and the
discretization is returned as the rk x 2 matrix (MATLAB cell array) `CC`
with `CC[i, 1] = A_i` and `CC[i, 2] = B_i`.

`rhs` is the matrix discretizing the forcing term (with degrees of freedom
removed when `flag = 0`, the default, which imposes the boundary conditions;
`flag = 1` does not), `bb` and `gg` store the discretized linear constraints
and their nonhomogeneous parts (left, right, up, down), `Px`, `Py` the
permutation matrices that make the boundary conditions linearly
independent, and `xsplit` (`ysplit`) = 1 if the even and odd modes decouple
in the 1st (2nd) variable.
"""
function chebop2_discretize(N::ChebOp2, f, m, n, flag = 0)
    m = Int(m)
    n = Int(n)

    # Get information of PDE and pref.
    A = getfield(N, :coeffs)
    rect = getfield(N, :domain)
    pref = chebfunpref()
    tol = pref.cheb2Prefs.chebfun2eps
    xorder = getfield(N, :xorder)
    yorder = getfield(N, :yorder)

    # Check if the PDO was given as a variable coefficient PDO with the
    # notation @(x,y,u), but is actually a constant coefficient PDO.
    if _chebop2_iscell(A)
        doesNotDependOnXorY = all(a -> a isa Number, getfield(N, :coeffs))
        if doesNotDependOnXorY
            A = permutedims(_chebop2_cell2mat(A))
        end
    end

    # Convert matrix of coefficients to a discretization for the PDE using
    # the singular value decomposition.  We find the rank of the PDE operator
    # and then use the optimal low rank expansion of the operator as a way to
    # discretise the PDE.
    local U, S, V, rk, na, nb
    if _chebop2_isempty(getfield(N, :V)) || _chebop2_isempty(getfield(N, :U))
        if _chebop2_iscell(A)
            counter = 1
            U = Matrix{Any}(nothing, size(A, 1), 1)
            V = Matrix{Any}(nothing, size(A, 2), 1)
            for jj in 1:size(A, 1)
                for kk in 1:size(A, 2)
                    a = A[jj, kk]
                    if a isa ChebFun2
                        if abs(vscale(a)) > tol
                            C, D, R = cdr(a; nargout = 3)
                            for col in 1:size(C, 2)
                                U = _chebop2_cellassign(U, jj, counter,
                                        mtimes(extractColumns(C, col), D[col, col]))
                                V = _chebop2_cellassign(V, kk, counter, extractColumns(R, col))
                                counter = counter + 1
                            end
                        end
                    elseif (a isa Number || a === nothing) && (_chebop2_isempty(a) || abs(a) > tol)
                        U = _chebop2_cellassign(U, jj, counter, a)
                        V = _chebop2_cellassign(V, kk, counter, 1)
                        counter = counter + 1
                    end
                end
            end
            rk = size(U, 2)
            S = Matrix{Float64}(I, rk, rk)
            na = size(U, 1)
            nb = size(V, 1)
        else
            # Compute the SVD of the coefficient matrix.
            F = svd(Matrix(transpose(A)); full = true)
            U, s, V = F.U, F.S, F.V
            # Find the rank of A, which is also the rank of the PDE operator
            # and construct the low rank expansion for A.
            rk = findlast(>(tol), s)
            U = U[:, 1:rk]
            S = Matrix(Diagonal(s[1:rk]))
            V = V[:, 1:rk]
            na, nb = size(A, 2), size(A, 1)
        end
    else
        rk = size(getfield(N, :S), 2)
        U = getfield(N, :U)
        V = getfield(N, :V)
        S = getfield(N, :S)
        na = size(U, 1)
        nb = size(V, 1)
    end

    # Construct the discretisation in matrix equation form.
    CC = Matrix{Any}(undef, rk, 2)

    for jj in 1:rk
        RIGHT = _chebop2_unconstrainedMatrixEquation(V, jj, n, xorder, rect[1:2]) # jjth term on the right.
        LEFT = _chebop2_unconstrainedMatrixEquation(U, jj, m, yorder, rect[3:4])  # jjth term on the left.

        # Balance out the scaling from the singular value. This does slightly
        # improve the accuracy.
        singvalue = msqrt(S[jj, jj])
        CC[jj, 2] = singvalue * RIGHT
        CC[jj, 1] = singvalue * LEFT
    end

    # Test to see if we can solve subproblems. This checks if the PDE
    # operator contains differential terms of the same parity.
    ysplit = 0
    xsplit = 0
    if !_chebop2_iscell(U) && !_chebop2_iscell(V)
        emask = 1:2:na
        omask = 2:2:na
        if min(mnorm(U[emask, :]), mnorm(U[omask, :])) < 10 * tol
            ysplit = 1
        end
        emask = 1:2:nb
        omask = 2:2:nb
        if min(mnorm(V[emask, :]), mnorm(V[omask, :])) < 10 * tol
            xsplit = 1
        end
    end

    # We have a discretisation for the PDE operator, now let's find a
    # discretisation for the boundary conditions.

    # If no boundary conditions is prescribed then make it empty.
    bcLeft = nothing
    leftVal = nothing
    bcRight = nothing
    rightVal = nothing
    bcUp = nothing
    upVal = nothing
    bcDown = nothing
    downVal = nothing

    if !_chebop2_isempty(getfield(N, :lbc)) # Left boundary conditions.
        bcLeft, leftVal = chebop2_constructBC(getfield(N, :lbc), -1, m, n, rect[3:4], rect[1:2], xorder)
    end
    if !_chebop2_isempty(getfield(N, :rbc)) # Right boundary conditions.
        bcRight, rightVal = chebop2_constructBC(getfield(N, :rbc), 1, m, n, rect[3:4], rect[1:2], xorder)
    end
    if !_chebop2_isempty(getfield(N, :ubc)) # Top boundary conditions.
        bcUp, upVal = chebop2_constructBC(getfield(N, :ubc), 1, n, m, rect[1:2], rect[3:4], yorder)
    end
    if !_chebop2_isempty(getfield(N, :dbc)) # Bottom boundary conditions.
        bcDown, downVal = chebop2_constructBC(getfield(N, :dbc), -1, n, m, rect[1:2], rect[3:4], yorder)
    end

    # For the down and up BCs we have B^TX = g^T.
    By = _chebop2_vcat(_chebop2_tr(bcUp), _chebop2_tr(bcDown))
    Gy = _chebop2_vcat(_chebop2_tr(upVal), _chebop2_tr(downVal))
    By, Gy, Py = _chebop2_canonicalBC(By, Gy)

    # For the left and right BCs we have X*B = g. We do the LU to B^T.
    Bx = _chebop2_vcat(_chebop2_tr(bcLeft), _chebop2_tr(bcRight))
    Gx = _chebop2_vcat(_chebop2_tr(leftVal), _chebop2_tr(rightVal))
    Bx, Gx, Px = _chebop2_canonicalBC(Bx, Gx)
    Bx = permutedims(Bx)
    Gx = permutedims(Gx) # Now transpose so that X*B = g;

    # Construct the RHS of the Sylvester matrix equation.

    # Complete the RHS (part of the RHS could have been in the operator):
    Nrhs = getfield(N, :rhs)
    if !_chebop2_isempty(Nrhs) && (Nrhs isa ChebFun2 || Nrhs isa Number)
        f = f + Nrhs
    end
    n2, n1 = length(f; nargout = 2)
    F = chebcoeffs2(f)

    # Map the RHS to the right ultraspherical space.
    lmap = ultraS_convertmat(n1, 0, yorder - 1)
    rmap = ultraS_convertmat(n2, 0, xorder - 1)
    F = lmap * F * transpose(rmap)

    # Place those coefficients of the forcing function onto the RHS.
    E = zeros(promote_type(Float64, eltype(F)), m, n)
    n1 = min(n1, m)
    n2 = min(n2, n)
    E[1:n1, 1:n2] = F[1:n1, 1:n2]

    local rhs
    if flag == 0 # Impose boundary conditions.
        # Use the eliminated boundary condition to place zeros in the columns
        # of the matrix equation discretization. There are rk columns to zero
        # out.
        for jj in 1:rk  # For term in the matrix equation.
            C, E = _chebop2_zeroDOF(CC[jj, 1], CC[jj, 2], E, By, Gy)
            CC[jj, 1] = C
            C, E = _chebop2_zeroDOF(CC[jj, 2], CC[jj, 1], permutedims(E), permutedims(Bx), permutedims(Gx))
            CC[jj, 2] = C
            E = permutedims(E)
        end

        # Remove degrees of freedom.
        nn = n - max(xorder, yorder)
        mm = m - max(xorder, yorder)
        df1 = max(0, xorder - yorder)
        df2 = max(0, yorder - xorder)
        for jj in 1:rk
            CC[jj, 1] = CC[jj, 1][1:mm, yorder+1:m-df1]
            CC[jj, 2] = CC[jj, 2][1:nn, xorder+1:n-df2]
        end
        # Truncation of righthand side.
        rhs = E[1:mm, 1:nn]
    else
        rhs = E
    end

    # Pass back the eliminated boundary conditions.
    bb = Any[bcLeft, bcRight, bcUp, bcDown]
    gg = Any[leftVal, rightVal, upVal, downVal]

    # Check boundary continunity conditions.

    # Check BCs at corners:
    allbc = 0.0
    for (bcA, valA, bcB, valB) in ((bcUp, upVal, bcRight, rightVal), (bcUp, upVal, bcLeft, leftVal),
                                   (bcDown, downVal, bcRight, rightVal), (bcDown, downVal, bcLeft, leftVal))
        if !_chebop2_isempty(bcA) && !_chebop2_isempty(valA) && !_chebop2_isempty(bcB) && !_chebop2_isempty(valB)
            # (MATLAB linear indexing val(end-4:end).)
            if norm(vec(valB)[end-4:end], Inf) < msqrt(tol) && norm(vec(valA)[end-4:end], Inf) < msqrt(tol)
                allbc = allbc + mnorm(transpose(valA) * bcB - transpose(bcA) * valB)
            end
        end
    end

    # [TODO]: Should there be an error if the compatibility conditions do
    # not match?

    return CC, rhs, bb, gg, Px, Py, xsplit, ysplit
end

# MATLAB U{i, j} = v for a cell array (grows with [] entries).
function _chebop2_cellassign(C::Matrix{Any}, i, j, v)
    if i > size(C, 1) || j > size(C, 2)
        C = _chebop2_padcell(C, max(i, size(C, 1)), max(j, size(C, 2)))
    end
    C[i, j] = v
    return C
end

# MATLAB .' of a possibly empty ([]) array.
_chebop2_tr(::Nothing) = nothing
_chebop2_tr(A::AbstractVecOrMat) = permutedims(A isa AbstractVector ? reshape(A, :, 1) : A)

# MATLAB [A; B] where [] entries are ignored.
function _chebop2_vcat(args...)
    nonempty = [a for a in args if !_chebop2_isempty(a)]
    isempty(nonempty) && return zeros(0, 0)
    return vcat(nonempty...)
end

# Construct the unconstrained Matrix Equation. Adding in the constraints later.
function _chebop2_unconstrainedMatrixEquation(ODE, jj, n, order, dom)
    B = spzeros(n, n)
    for kk in 1:size(ODE, 1)
        # Get conversion and differentiation matrices:
        S = ultraS_convertmat(n, kk - 1, order - 1)
        D = mpower(2 / (dom[2] - dom[1]), kk - 1) * ultraS_diffmat(n, kk - 1)

        local A
        o = ODE[kk, jj]
        if _chebop2_iscell(ODE) && o isa ChebFun
            # Variable coefficient term:
            c = get(o, "coeffs")
            c = c isa AbstractArray && !(c isa AbstractArray{<:Number}) ? c[1] : c
            M = ultraS_multmat(n, c, kk - 1)
            A = S * M * D
        elseif _chebop2_iscell(ODE) && !_chebop2_isempty(o)
            # Constant coefficient term in a variable coefficient ODE:
            A = o .* S * D
        elseif !_chebop2_iscell(ODE)
            # Constant coefficient term in a constant coefficient ODE:
            A = o .* S * D
        else
            # Empty cell in array, so no term:
            A = spzeros(n, n)
        end

        # Form the ODE operator:
        B = B + A
    end
    return B
end

# CANONICALBC   Form a linear combination of the boundary conditions so that
# they can be used for imposing on the PDE.
function _chebop2_canonicalBC(B, G)
    if isempty(B)
        # No boundary conditions (MATLAB: P = speye(0), empty LU).
        return B, G, spzeros(size(B, 2), size(B, 2))
    end
    P = _chebop2_nonsingularPermute(B)
    B = B * P
    Fl = lu(Matrix(B); check = false)
    # MATLAB [L, U] = lu(B): L = P'*L (permuted lower triangular), so that
    # L \ G is the solve with the row permutation applied first.
    L = Fl.L
    B = Fl.U
    G = L \ G[Fl.p, :]

    # Scale so that B is unit upper triangular.
    local D
    if minimum(size(B)) > 1
        D = Diagonal(1 ./ diag(B))
    else
        D = 1 / B[1, 1]
    end
    B = D * B
    G = D * G
    return B, G, P
end

# NONSINGULARPERMUTE   Permute the columns of B to ensure that the principal
# m*m submatrix of B is nonsingular, where m = size(B, 1).
#
# Note: This is needed for solving the matrix equations with linear
# constraints, see DPhil thesis of Alex Townsend (section 6.5).
function _chebop2_nonsingularPermute(B)
    m = size(B, 1)
    k = 1

    # [TODO]: improve this check.
    # Try each mxm block in a linear fashion:
    while mrank(B[:, k:m+k-1]) < m
        k = k + 1
        if m + k > size(B, 2)
            cheb_error("CHEBFUN:CHEBOP2:discretize:nonsingularPermute:BCs",
                       "Boundary conditions are linearly dependent.")
        end
    end

    P = sparse(1.0I, size(B, 2), size(B, 2))
    P = P[:, [collect(k:m+k-1); collect(1:k-1); collect(m+k:size(B, 2))]]
    return P
end

# ZERODOF   Eliminate so degrees of freedom in the matrix equation can be
# removed.
function _chebop2_zeroDOF(C1, C2, E, B, G)
    T = promote_type(eltype(C1), eltype(B))
    C1 = Matrix{T}(C1)
    TE = promote_type(eltype(E), eltype(G), eltype(C1), eltype(C2))
    E = Matrix{TE}(E)
    C2t = transpose(C2)
    for ii in 1:size(B, 1) # For each boundary condition, zero a column.
        for kk in 1:size(C1, 1)
            if abs(C1[kk, ii]) > 10 * eps()
                c = C1[kk, ii] # Constant required to zero entry out.
                C1[kk, :] = C1[kk, :] - c * B[ii, :]
                E[kk, :] = E[kk, :] - vec(c * transpose(G[ii, :]) * C2t)
            end
        end
    end
    return sparse(C1), E
end

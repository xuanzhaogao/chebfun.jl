# Matrix equation solvers of @chebop2 (static methods): adi.m, fadi.m,
# adiShifts.m, bartelsStewart.m.

"""
    X = chebop2_adi(A, B, F, p, q)

Alternating direction implicit method for solving the Sylvester equation

    A*X - X*B = F

with shift parameters `p` and `q` (port of the static method chebop2.adi).

Reference: Lu & Wachspress, Solution of Lyapunov equations by alternating
direction implicit iteration, Comp. & Math. with Appl., 21.9 (1991), 43-58.
"""
function chebop2_adi(A, B, F, p, q)
    m = size(A, 1)
    n = size(B, 1)
    T = promote_type(eltype(A), eltype(B), eltype(F), eltype(p), eltype(q), Float64)
    X = zeros(T, m, n)
    Im = sparse(one(Float64) * I, m, m)
    In = sparse(one(Float64) * I, n, n)
    for j in 1:numel(p)
        X = (F - (A + q[j] * Im) * X) / (B + q[j] * In)
        X = (A + p[j] * Im) \ (F - X * (B + p[j] * In))
    end
    return X
end

"""
    UX, DX, VX = chebop2_fadi(A, B, M, N, p, q)

Factored alternating direction implicit method: solves the Sylvester equation

    A*X - X*B = M*N.'

with ADI shifts `p` and `q`; the righthand side is given in low rank form,
and the solution is returned as `X = UX*DX*VX.'` (port of the static method
chebop2.fadi).

Reference: Benner, Li & Truhar, On the ADI method for Sylvester equations,
J. Comput. Appl. Math. 233.4 (2009), 1035-1045.
"""
function chebop2_fadi(A, B, M, N, p, q)
    m, rho = size(M, 1), size(M, 2)
    n = size(N, 1)
    RankOfSolution = rho * numel(p)
    T = promote_type(eltype(A), eltype(B), eltype(M), eltype(N), eltype(p), eltype(q), Float64)
    UX = zeros(T, m, RankOfSolution)
    VX = zeros(T, n, RankOfSolution)
    DX = Matrix(Diagonal(vec(kron(rowmat(collect(q) .- collect(p)), ones(1, rho)))))
    Im = sparse(one(Float64) * I, m, m)
    In = sparse(one(Float64) * I, n, n)
    UX[:, 1:rho] = (A + p[1] * Im) \ Matrix(M)
    VX[:, 1:rho] = (B + q[1] * In) \ Matrix(N)
    for j in 1:numel(p)-1
        UX[:, j*rho.+(1:rho)] = (A + q[j] * Im) * ((A + p[j+1] * Im) \ UX[:, (j-1)*rho.+(1:rho)])
        VX[:, j*rho.+(1:rho)] = (B + p[j] * In) * ((B + q[j+1] * In) \ VX[:, (j-1)*rho.+(1:rho)])
    end
    return UX, DX, VX
end

"""
    p, q = chebop2_adiShifts(a, b, c, d, tol)

ADI shifts for solving `A*X - X*B = F` with the ADI method when A and B have
eigenvalues lying in [a, b] and [c, d], respectively (a < b < c < d,
0 < tol < 1).  Port of the static method chebop2.adiShifts (optimal shifts
from a Mobius transform and Jacobi elliptic functions).
"""
function chebop2_adiShifts(a, b, c, d, tol)
    a, b, c, d, tol = float(a), float(b), float(c), float(d), float(tol)
    gam = (c - a) * (d - b) / (c - b) / (d - a)               # Cross-ratio of a,b,c,d
    # Calculate Mobius transform T:{-alp,-1,1,alp}->{a,b,c,d} for some alp:
    alp = -1 + 2 * gam + 2 * msqrt(gam^2 - gam)                # Mobius exists with this t
    A = det([-a*alp a 1; -b b 1; c c 1])                       # Determinant formulae for Mobius
    B = det([-a*alp -alp a; -b -1 b; c 1 c])
    C = det([-alp a 1; -1 b 1; 1 c 1])
    D = det([-a*alp -alp 1; -b -1 1; c 1 1])
    T = z -> (A .* z .+ B) ./ (C .* z .+ D)                    # Mobius transform
    J = Int(ceil(mlog(16 * gam) * mlog(4 / tol) / pi^2))       # Number of ADI iterations
    local dn
    if alp > 1e7
        K = (2 * mlog(2.0) + mlog(alp)) + (-1 + 2 * mlog(2.0) + mlog(alp)) / alp^2 / 4
        m1 = 1 / alp^2
        u = collect(0.5:1:J-0.5) .* K ./ J
        sech_u = 1 ./ mcosh(u)
        dn = sech_u .+ 0.25 .* m1 .* (msinh(u) .* mcosh(u) .+ u) .* mtanh(u) .* sech_u
    else
        K = mellipke(1 - 1 / alp^2)[1]
        _, _, dn = mellipj(collect(0.5:1:J-0.5) .* K ./ J, 1 - 1 / alp^2) # ADI shifts for [-1,-1/t]&[1/t,1]
    end
    p = T(-alp .* dn)
    q = T(alp .* dn)                                           # ADI shifts for [a,b]&[c,d]
    return p, q
end

"""
    X = chebop2_bartelsStewart(A, B, C, D, E, xsplit, ysplit)

Solution to the generalized Sylvester matrix equation

    A*X*B.' + C*X*D.' = E

by the Bartels-Stewart algorithm of Gardiner, Laub, Amato & Moler (ACM TOMS
18(2), 1992), using QZ factorizations (port of the static method
chebop2.bartelsStewart).  If `xsplit` (`ysplit`) is true, the even and odd
modes decouple in the x (y) direction and the QZ factorizations are computed
on the two subproblems.
"""
function chebop2_bartelsStewart(A, B, C, D, E, xsplit, ysplit)
    tol = eps()

    # If the RHS is zero then the solution is the zero solution (assuming
    # uniqueness).
    if mnorm(E) < 10 * tol
        return zeros(size(E))
    end

    # If the equation is even/odd in the x-direction then we can split the
    # problem into two subproblems. We enforce P and S as upper triangular
    # because they are up to rounding errors, and we need to do back
    # substitution with them.
    if mtrue(ysplit)
        # This is equivalent to qz(full(A),full(C)), but faster.
        P, S, Q1, Z1 = _chebop2_qzsplit(A, C)
        P = triu(P)
        S = triu(S)
    else
        P, S, Q1, Z1 = mqz(Matrix(A), Matrix(C))
        P = triu(P)
        S = triu(S)
    end

    # If the PDE is even/odd in the y-direction then we can split (further)
    # into double as many subproblems.
    if mtrue(xsplit)
        # Faster QZ when even/odd modes decouple in x-direction:
        T, R, Q2, Z2 = _chebop2_qzsplit(D, B)
    else
        # QZ does not take matrices in sparse format:
        T, R, Q2, Z2 = mqz(Matrix(D), Matrix(B))
    end

    # Now use the generalised Bartels--Stewart solver found in Gardiner et
    # al. (1992).  The Sylvester matrix equation now contains quasi
    # upper-triangular matrices and we can do a backwards substitution.

    # transform the righthand side.
    F = Q1 * E * transpose(Q2)

    # Solution will be a m by n matrix.
    m = size(A, 1)
    n = size(B, 1)
    Ty = promote_type(eltype(F), eltype(P), eltype(S), eltype(R), eltype(T))
    Y = zeros(Ty, m, n)

    # Do a backwards substitution type algorithm to construct the solution.
    k = n
    PY = zeros(Ty, m, max(m, n))
    SY = zeros(Ty, m, max(m, n))

    # Construct columns n,n-1,...,3,2 of the transformed solution.  The first
    # column is treated as special at the end.
    while k > 1
        # There are two cases, either the subdiagonal contains a zero
        # T(k,k-1)=0 and then it is a backwards substitution, or T(k,k-1)~=0
        # and then we solve a 2x2 system instead.
        if T[k, k-1] == 0
            # Simple case (almost always end up here).
            rhs = F[:, k]
            if k < n
                PY[:, k+1] = P * Y[:, k+1]
                SY[:, k+1] = S * Y[:, k+1]
                for jj in k+1:n
                    rhs = rhs - R[k, jj] * PY[:, jj] - T[k, jj] * SY[:, jj]
                end
            end
            # find the kth column of the transformed solution.
            Y[:, k] = _chebop2_backslash(R[k, k] * P + T[k, k] * S, rhs)
            # go to next column
            k = k - 1
        else
            # This is a straight copy from the Gardiner et al. paper, and
            # just solves for two columns at once. (works because of
            # quasi-triangular matrices.
            # Operator reduction.
            rhs1 = F[:, k-1]
            rhs2 = F[:, k]
            for jj in k+1:n
                yj = Y[:, jj]
                rhs1 = rhs1 - R[k-1, jj] * P * yj - T[k-1, jj] * S * yj
                rhs2 = rhs2 - R[k, jj] * P * yj - T[k, jj] * S * yj
            end
            # 2 by 2 system.
            SM = zeros(Ty, 2 * n, 2 * n)
            up = 1:n
            down = n+1:2*n
            SM[up, up] = R[k-1, k-1] * P + T[k-1, k-1] * S
            SM[up, down] = R[k-1, k] * P + T[k-1, k] * S
            SM[down, up] = R[k, k-1] * P + T[k, k-1] * S
            SM[down, down] = R[k, k] * P + T[k, k] * S
            # Permute the columns and rows:
            Spermuted = zeros(Ty, 2 * n, 2 * n)
            Spermuted[1:2:2*n, 1:2:2*n] = SM[1:n, 1:n]
            Spermuted[2:2:2*n, 2:2:2*n] = SM[n+1:2*n, n+1:2*n]
            # Solve.
            UM = Spermuted \ [rhs1; rhs2]
            Y[:, k-1] = UM[up]
            Y[:, k] = UM[down]
            PY[:, k] = P * Y[:, k]
            PY[:, k-1] = P * Y[:, k-1]
            SY[:, k] = S * Y[:, k]
            SY[:, k-1] = S * Y[:, k-1]
            # We solved for two columns so go two columns further.
            k = k - 2
        end
    end

    if k == 1
        # Now we have just the first column to compute.
        rhs = F[:, 1]
        PY[:, 2] = P * Y[:, 2]
        SY[:, 2] = S * Y[:, 2]
        for jj in 2:n
            rhs = rhs - R[1, jj] * PY[:, jj] - T[1, jj] * SY[:, jj]
        end
        Y[:, 1] = _chebop2_backslash(R[1, 1] * P + T[1, 1] * S, rhs)
    end

    # We have now computed the transformed solution so we just transform it
    # back.
    return Z1 * Y * transpose(Z2)
end

# MATLAB A \ b: triangular matrices are detected and solved by substitution.
function _chebop2_backslash(A::AbstractMatrix, b)
    if istriu(A)
        return UpperTriangular(A) \ b
    elseif istril(A)
        return LowerTriangular(A) \ b
    end
    return A \ b
end

# QZSPLIT   A faster qz factorisation for problems that decouple.
#
# This is equivalent to standard qz, except we take account of symmetry to
# reduce the computational requirements of the QZ factorisation.
function _chebop2_qzsplit(A, C)
    # Do the QZ by splitting the problem into two subproblems.
    A = Matrix(A)
    A1 = A[1:2:end, 1:2:end]
    C = Matrix(C)
    C1 = C[1:2:end, 1:2:end]
    P1, S1, Q1, Z1 = mqz(A1, C1)

    A2 = A[2:2:end, 2:2:end]
    C2 = C[2:2:end, 2:2:end]
    P2, S2, Q2, Z2 = mqz(A2, C2)

    return _chebop2_reform(P1, P2, S1, S2, Q1, Q2, Z1, Z2)
end

# REFORM   Recombine subproblems to form the QZ factorization.
function _chebop2_reform(P1, P2, S1, S2, Q1, Q2, Z1, Z2)
    # Initialise all the variables.
    hf1 = size(P1, 1)
    n = 2 * hf1 - 1
    T = promote_type(eltype(P1), eltype(P2))
    P = zeros(T, n, n)
    S = zeros(T, n, n)
    Q = zeros(T, n, n)
    Z = zeros(T, n, n)

    # Push the subproblem back together.
    P[1:hf1, 1:hf1] = P1
    P[hf1+1:end, hf1+1:end] = P2

    S[1:hf1, 1:hf1] = S1
    S[hf1+1:end, hf1+1:end] = S2

    Q[1:hf1, 1:2:end] = Q1
    Q[hf1+1:end, 2:2:end] = Q2

    Z[1:2:end, 1:hf1] = Z1
    Z[2:2:end, hf1+1:end] = Z2

    return P, S, Q, Z
end

# Port of @chebop2/separableFormat.m and truncate.m (static methods).

"""
    cellU, S, cellV = chebop2_separableFormat(N::ChebOp2)
    cellU, S, cellV = chebop2_separableFormat(A, xorder, yorder, domain)

Compute a separable representation of a linear partial differential operator
with (variable) coefficients `A` (a `Matrix{Any}`, MATLAB cell array; rows:
y-derivatives, columns: x-derivatives), port of the static method
chebop2.separableFormat.  These representations can then be used to derive
a 2D spectral method from 1D ideas: the operator is

    sum_r S[r,r] * (sum_j cellU[j,r](y) d^(j-1)/dy^(j-1)) (sum_k cellV[k,r](x) d^(k-1)/dx^(k-1)).

This uses the tensor-train decomposition and Proposition 4.2 of A. Townsend
and S. Olver, The automatic solution of partial differential equations using
a global spectral method, J. Comput. Phys. 299 (2015).
"""
function chebop2_separableFormat(A, xorder = nothing, yorder = nothing, domain = nothing)
    if A isa ChebOp2
        N = A
        A = getfield(N, :coeffs)
        xorder = getfield(N, :xorder)
        yorder = getfield(N, :yorder)
        domain = getfield(N, :domain)
    end
    xorder = Int(xorder)
    yorder = Int(yorder)

    # Loop over coefficients of A. Find coefficient of highest degree. We
    # will need this to recover the variable coefficients:
    n = 10
    for jj in 1:size(A, 1)
        for kk in 1:size(A, 2)
            if A[jj, kk] isa ChebFun2
                xdeg, ydeg = length(A[jj, kk]; nargout = 2)    # get degrees
                n = max(xdeg, ydeg, n) + 1                     # take maximum degree we find
            end
        end
    end

    # Set up Chebyshev points that we need:
    x = vec(chebpts(xorder + 1))
    s = vec(chebpts(n, domain[1:2]))
    y = vec(chebpts(yorder + 1))
    t = vec(chebpts(n, domain[3:4]))
    sz = (xorder + 1, n, yorder + 1, n)
    xx = [x[i] for i in 1:sz[1], j in 1:sz[2], k in 1:sz[3], l in 1:sz[4]]
    yy = [y[k] for i in 1:sz[1], j in 1:sz[2], k in 1:sz[3], l in 1:sz[4]]
    newx, newy = _sa_meshgrid(s, t)

    # We need to apply Proposition 4.2 from [1]. Use the linear operator T
    # motivated by umbral calculus. That is, convert
    #
    #       d^j/dx^j-> x^j
    #       d^j/dy^j-> y^j
    #         x     -> s
    #         y     -> t
    # We obtain a function of 4 variables, H(x,s,y,t). See [1].
    H = 0 .* xx
    for jj in 1:size(A, 1)
        for kk in 1:size(A, 2)
            a = A[jj, kk]
            if a isa Number && !(a == 0)
                H = H .+ a .* mpower(xx, kk - 1.0) .* mpower(yy, jj - 1.0)
            elseif a isa ChebFun2
                vals = transpose(feval(a, newx, newy))
                v = reshape(Matrix(vals), 1, n, 1, n)
                out = repeat(v, xorder + 1, 1, yorder + 1, 1)
                H = H .+ out .* mpower(xx, kk - 1.0) .* mpower(yy, jj - 1.0)
            end
        end
    end

    # Using tensor-train ideas. Calculate the splitting rank of the function
    # H(x,s,y,t):
    A = reshape(H, n * (xorder + 1), n * (yorder + 1))
    F = svd(A)
    sv = F.S
    rk = findlast(v -> abs(v / sv[1]) > 1000 * eps(), sv)  # splitting rank

    # Restrict to singular vectors of interest.
    S = Matrix(Diagonal(sv[1:rk]))
    U = F.U[:, 1:rk]
    V = F.V[:, 1:rk]

    # We have the splitting rank of the PDO, now we want the corresponding
    # separable representation. The following is tricky to get right...
    cellU = Matrix{Any}(nothing, yorder + 1, rk)
    cellV = Matrix{Any}(nothing, xorder + 1, rk)
    # Matrices to convert ChebT -> monomials:
    converty = fliplr(_chebop2_polymat(poly(chebpoly(0:yorder))))
    convertx = fliplr(_chebop2_polymat(poly(chebpoly(0:xorder))))

    # Figure out the separable representation:
    for jj in 1:rk
        # This is giving us the 1D ODEs that go on the right in the
        # generalized Sylvester matrix equation:
        f1 = chebfun2_vals2coeffs(reshape(U[:, jj], xorder + 1, n))  # @(x, s)
        f1 = transpose(f1) * convertx
        for kk in 1:xorder+1
            cellV[kk, jj] = chebfun(f1[:, kk], domain[1:2], "coeffs")
        end

        # This is giving us the 1D ODEs that go on the left in the
        # generalized Sylvester matrix equation:
        f2 = chebfun2_vals2coeffs(reshape(conj(V[:, jj]), yorder + 1, n))  # @(y, t)
        f2 = transpose(f2) * converty
        for kk in 1:yorder+1
            cellU[kk, jj] = chebfun(f2[:, kk], domain[3:4], "coeffs")
        end
    end
    return cellU, S, cellV
end

# poly(chebpoly(0:k)) as a matrix (one row per polynomial).
_chebop2_polymat(P::AbstractMatrix) = P
_chebop2_polymat(P::AbstractVector) = reshape(P, 1, :)
_chebop2_polymat(P::Number) = fill(float(P), 1, 1)

"""
    a = chebop2_truncate(a, tol)

Truncation of CHEBOP2 coefficient vectors (port of the static method
chebop2.truncate): removes the trailing entries of `a` which are below
absolute value `tol`.
"""
function chebop2_truncate(a, tol)
    # Fast binary search.
    factor = 2
    while true
        cut = floor(Int, length(a) * (1 - 1 / factor))
        if cut < 1 || length(a) <= 1
            break
        end
        if mmaximum(vec(abs.(a[cut:end]))) < tol
            a = a[1:cut]
        else
            factor = factor * 2
        end
        if factor > 16
            break
        end
    end

    if length(a) <= 1
        return a
    end

    # Slower truncation to finish the job.
    while abs(a[end]) < tol
        a = a[1:end-1]
    end
    return a
end

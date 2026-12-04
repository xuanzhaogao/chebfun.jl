# Port of @chebfun/gmres.m.

"""
    u = gmres(A, f)
    u = gmres(A, f, restart, tol, maxit, M1inv, M2inv)
    u, flag = gmres(A, f, ...; nargout = 2)
    u, flag, normres = gmres(A, f, ...; nargout = 3)
    u, flag, normres, Q = gmres(A, f, ...; nargout = 4)

Iterative solution of chebfun operator equations (port of @chebfun/gmres.m).
Attempts to solve the operator equation `A(u) = f`, where `f` and `u` are
CHEBFUNs and `A` is a function defining a linear operator on CHEBFUNs.

* `restart`: restart parameter; use `Inf` (default) or `nothing` for no
  restarts.
* `tol`: the residual norm is less than `tol` relative to the norm of `f`
  (default 1e-10).
* `maxit`: stop after `maxit` total iterations (default 36).
* `M1inv`, `M2inv`: left and right preconditioners, defined as functions.
  They should approximate the inverse of `A`.  (This usage of
  preconditioners differs from that in the built-in GMRES.)

`flag` is 0 if GMRES converged to the desired tolerance within `maxit`
iterations and 1 otherwise.  `normres` is the vector of relative residual
norms of all iterations (note the output ordering is not the same as for the
built-in GMRES); asking for it (`nargout > 2`) also prints updates on the
progress of the iteration.  With `nargout < 2` the final relative residual is
printed (as in MATLAB).

Example (a simple Volterra integral equation):

    f = chebfun(x -> exp(-4x^2), [-1, 1])
    A = u -> cumsum(u) + 20*u
    u = gmres(A, f, Inf, 1e-14)

See also `mldivide`.
"""
function gmres(L, f, m = Inf, tol = 1e-10, maxiter = 36, M1inv = nothing, M2inv = nothing;
               nargout::Int = 1)
    # Parse inputs and supply defaults ([] / nothing -> default):
    m = _isemptyval(m) ? Inf : m
    tol = _isemptyval(tol) ? 1e-10 : tol
    maxiter = _isemptyval(maxiter) ? 36 : maxiter
    M1inv = (M1inv isa AbstractArray && isempty(M1inv)) ? nothing : M1inv
    M2inv = (M2inv isa AbstractArray && isempty(M2inv)) ? nothing : M2inv
    showtrace = (nargout > 2)

    if m == 0
        # No restarts:
        m = Inf
    end
    # Avoid warning about Inf in for loop:
    m = Int(min(m, maxiter + 1))

    # Initialise:
    u = chebfun(0, domain(f))
    normb = norm(f)
    r = f
    if M1inv !== nothing
        r = M1inv(r)
    end
    normres = [norm(r) / normb]

    flag = 0
    Q = nothing
    j = 1                                              # total iterations
    while (normres[j] > tol) && (j < maxiter)          # outer iterations

        H = zeros(ComplexF64, m + 1, m)
        QTb = [norm(r)]
        Q = rdivide(r, QTb[1])                         # Krylov basis
        local P, R
        n = 0

        for nn in 1:m                                  # inner iterations
            n = nn

            # Next Krylov vector, with preconditioners.
            q = extractColumns(Q, n)
            if M2inv !== nothing
                q = M2inv(q)
            end
            v = L(q)

            if M1inv !== nothing
                v = M1inv(v)
            end

            # Modified Gram-Schmidt iteration.
            for k in 1:n
                Qk = extractColumns(Q, k)
                h = _linalg_scalar(mtimes(adjoint(Qk), v))
                H[k, n] = h
                v = minus(v, mtimes(h, Qk))
            end
            H[n+1, n] = norm(v)

            # Use QR factorization to find the residual norm.
            # TODO: This could be made more efficient (worthwhile?).
            push!(QTb, 0)                              # by orthogonality
            j = j + 1
            P, R = _linalg_qrfull(narrowreal(H[1:n+1, 1:n]))
            push!(normres, abs(P[1, n+1] * QTb[1]) / normb)

            # Done?
            if normres[j] < tol
                showtrace = false
                flag = 0
                break
            end

            # Trace iteration--for debugging, not an official option.
            if showtrace && (rem(j - 1, 5) == 0)
                @printf("Iteration %2i: relative residual norm = %.3e\n", j - 1, normres[j])
            end

            # Give up?
            if j == maxiter + 1
                cheb_warn("CHEBFUN:CHEBFUN:gmres:maxiter", "Maximum number of iterations reached.")
                showtrace = false
                break
            end

            # New basis vector:
            Q = assignColumns(Q, n + 1, rdivide(v, real(H[n+1, n])))

            # Reorthogonalize (for research only--not an official option).
            if rem(n, Inf) == 0
                Q = qr(Q, 0)
            end

        end   # end inner iterations

        y = R[1:n, 1:n] \ (P[:, 1:n]' * QTb)          # least squares soln
        u0 = mtimes(extractColumns(Q, 1:n), _linalg_mat(y))   # new part of solution
        if M2inv !== nothing
            u0 = M2inv(u0)
        end
        u = plus(u, u0)                                # solution
        v = L(u0)
        if M1inv !== nothing
            v = M1inv(v)
        end
        r = minus(r, v)                                # new residual
        if showtrace
            println("  (restart)")
        end

    end   # end outer iterations

    if j >= maxiter
        flag = 1
    end
    if nargout < 2
        @printf("\n  Final relative residual: %.3e\n\n", normres[end])
    end

    nargout <= 1 && return u
    nargout == 2 && return u, flag
    nargout == 3 && return u, flag, normres
    return u, flag, normres, Q
end

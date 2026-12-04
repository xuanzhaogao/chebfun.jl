# Port of @chebop/gmres.m, pcg.m and minres.m: Krylov methods for
# second-order linear ODEs, preconditioned by indefinite integration.

# Common setup of GMRES/PCG/MINRES: check the CHEBOP, grab the Dirichlet
# boundary values, and return the operator as a function (x, u) -> ...
function _chebop_krylovSetup(L::ChebOp, name::String, bcmsg::String)
    # Only continue if L is a linear chebop:
    if !all(islinear(L))
        cheb_error("CHEBFUN:CHEBOP:pcg:nonlinear",
                   "$name supports only linear CHEBOP instances.")
    end
    # At the moment, we need a second-order differential equation:
    LinearOp = linop(L)
    if LinearOp.diffOrder[1] != 2
        cheb_error("CHEBFUN:CHEBOP:pcg:DiffOrder", "$name supports only second-order ODEs.")
    end
    # Grab boundary conditions from chebop:
    if _isemptyval(L.lbc)
        left_bc = 0.0
    else
        left_bc = L.lbcShow
        if !(left_bc isa Real || left_bc isa AbstractArray{<:Real})
            cheb_error("CHEBFUN:CHEBOP:pcg:leftbc", bcmsg * " Please supply N.lbc = double.")
        end
    end
    if _isemptyval(L.rbc)
        right_bc = 0.0
    else
        right_bc = L.rbcShow
        if !(right_bc isa Real || right_bc isa AbstractArray{<:Real})
            cheb_error("CHEBFUN:CHEBOP:pcg:rightbc", bcmsg * " Please supply N.rbc = double.")
        end
    end
    op = L.op
    n = _chebop_nargin(op)
    if n == 1
        op1 = op
        op = (x, u) -> op1(u)
    elseif n != 2
        cheb_error("chebop:pcg:DiffOpNargin",
                   "The differential operator must have one or two input arguments.")
    end
    return op, Float64.(vec(collect(left_bc))), Float64.(vec(collect(right_bc)))
end

# Particular solution Z satisfying the boundary conditions, and the projected
# preconditioned right-hand side G (common to GMRES/PCG/MINRES).
function _chebop_krylovRHS(f, x, dom, Lfun, R1, R2, Pi, left_bc, right_bc, tol)
    R2f = R2(f)
    PiR2f = Pi(R2f)
    ends = [dom[1], dom[end]]
    if norm(R2f - PiR2f) > tol || norm(left_bc) > tol || norm(right_bc) > tol
        # Compute a particular solution satisfying the BCs from a polynomial
        # basis:
        basis = Any[x .^ k for k in 0:4]
        A = zeros(4, length(basis))
        for jj in 1:length(basis)
            A[1:2, jj] = vec(feval(R1(R2(Lfun(basis[jj]))), ends))
            A[3:4, jj] = vec(feval(basis[jj], ends))
        end
        b = [vec(feval(R1(R2f), ends)); left_bc; right_bc]
        coef = with_warnings_off("all") do
            A \ b
        end
        z = coef[1] * basis[1]
        for jj in 2:length(basis)
            z = z + coef[jj] * basis[jj]
        end
        g = Pi(R2f - R2(Lfun(z)))
    else
        g = PiR2f
        z = 0 * f
    end
    return g, z
end

"""
    u = gmres(N, f[, restart[, tol[, maxit[, R1[, R2[, u0]]]]]])
    u, flag, relres, iter, resvec = gmres(N, f, ...; nargout = 5)

Port of CHEBOP/GMRES: preconditioned GMRES for the linear ODE `N(u) = f`,
where `N` is a uniformly elliptic second-order operator
`(a(x) u')' + b(x) u' + c(x) u` with Dirichlet boundary conditions (given as
numbers in N.lbc / N.rbc).  The indefinite integral is the preconditioner
(only the default preconditioners are supported).  `restart` (default:
unrestarted), `tol` (default cheboppref().bvpTol), `maxit` (default
cheboppref().maxIter) and `u0` (initial guess) are optional.  `flag` is 0
on convergence, 1 if maxit was reached, 3 if GMRES stagnated.
"""
function gmres(L::ChebOp, f, restart = nothing, tol = nothing, maxit = nothing,
               R1 = nothing, R2 = nothing, u0 = nothing, varargin...; nargout::Int = 1)
    Lop, left_bc, right_bc = _chebop_krylovSetup(L, "GMRES",
        "GMRES only supports Dirichlet boundary conditions.")

    # Norm of righthand side function:
    n2f = norm(f, 2)
    dom = domain(f)

    # Convert the operator to the form -(a u')' + b u' + c u:
    x = chebfun(t -> t, dom)
    c = Lop(x, 1 + 0 * x)
    bminusa = Lop(x, x) - c .* x
    a = -Lop(x, x .^ 2 / 2) + bminusa .* x + c .* x .^ 2 / 2
    b = bminusa + diff(a)
    Lfun = v -> -diff(a .* diff(v)) + b .* diff(v) + c .* v

    # Restarted?
    restarted = !_isemptyval(restart)
    if _isemptyval(tol)
        tol = cheboppref().bvpTol
    end
    warned = false
    if tol < eps()
        cheb_warn("chebop:gmres:tooSmallTolerance", "Input tol is smaller than eps.")
        warned = true
        tol = eps()
    elseif tol >= 1
        cheb_warn("chebop:gmres:tooBigTolerance", "Input tol is bigger than 1.")
        warned = true
        tol = 1 - eps()
    end
    if _isemptyval(maxit)
        maxit = cheboppref().maxIter
    end
    if restarted
        outer = Int(maxit)
        inner = Int(restart)
    else
        outer = 1
        inner = Int(maxit)
    end

    # Preconditioners:
    if _isemptyval(R1)
        R1 = u -> cumsum(u)
    else
        cheb_error("chebop:gmres:OnlyDefaultPreconditionerAllowed",
                   "Only the default preconditioner is allowed.")
    end
    if _isemptyval(R2)
        R2 = u -> sum(u) - cumsum(u)
    else
        cheb_error("chebop:gmres:OnlyDefaultPreconditionerAllowed",
                   "Only the default preconditioner is allowed.")
    end
    # Projection onto mean-zero functions:
    Pi = g -> g - mean(g)
    # Preconditioned operator:
    T = v -> Pi(R2(Lfun(R1(v))))

    # Initial guess:
    if !_isemptyval(u0)
        if !domainCheck(f, u0)
            cheb_error("chebop:pcg:WrongInitGuessDomain",
                       "The initial guess has the wrong domain.")
        end
        u = u0
        Tu = T(u)
    else
        u = 0 * f
        Tu = u
    end
    if !isempty(varargin)
        cheb_error("chebop:gmres:TooManyInputs", "Too many input arguments.")
    end

    # Deal with the boundary conditions:
    g, z = _chebop_krylovRHS(f, x, dom, Lfun, R1, R2, Pi, left_bc, right_bc, tol)

    # Initialise:
    flag = 1
    umin = u                         # Iterate which has minimal residual so far
    imin = 0                         # "Outer" iteration at which xmin was computed
    jmin = 0                         # "Inner" iteration at which xmin was computed
    tolg = tol * norm(g)             # Relative tolerance
    stag = 0
    moresteps = 0
    maxmsteps = 5
    maxstagsteps = 3
    minupdated = false
    iter = [0, 0]
    relres = NaN

    r = g - Tu
    normr = norm(r, 2)               # Norm of residual
    normr_act = normr

    if normr <= tolg                 # Initial guess is a good enough solution
        flag = 0
        relres = normr / n2f
        resvec = [normr]
        u = R1(Pi(u)) + z
        out = (u, flag, relres, iter, resvec)
        return nargout <= 1 ? u : out[1:nargout]
    end

    normr = norm(r)                  # norm of the preconditioned residual
    n2g = norm(g)                    # norm of the preconditioned rhs
    tolg = tol * n2g
    if normr <= tolg                 # Initial guess is a good enough solution
        flag = 0
        relres = normr / n2g
        iter = [0, 0]
        resvec = [n2g]
        out = (u, flag, relres, iter, resvec)
        return nargout <= 1 ? u : out[1:nargout]
    end

    resvec = zeros(inner * outer + 1)  # Preallocate vector for norm of residuals
    resvec[1] = normr                  # resvec(1) = norm(b-A*x0)
    normrmin = normr                   # Norm of residual from xmin

    outiter = 0
    initer = 0
    Q = Any[]
    P = zeros(0, 0)
    R = zeros(inner, inner)
    QTb = Float64[]
    for oi in 1:outer
        outiter = oi
        H = zeros(0, 0)
        QTb = [norm(r)]
        Q = Any[r / QTb[1]]          # Krylov basis
        for ii in 1:inner
            initer = ii
            q = Q[initer]
            v = T(q)
            Hn = zeros(initer + 1, initer)
            Hn[1:size(H, 1), 1:size(H, 2)] = H
            H = Hn
            for k in 1:initer
                H[k, initer] = innerProduct(Q[k], v)
                v = v - H[k, initer] * Q[k]
            end
            H[initer+1, initer] = norm(v)
            push!(QTb, 0.0)          # by orthogonality
            # MATLAB's full QR: P is square, R has the size of H.
            F = qr(H)
            P = _chebop_fullQ(H, F)
            R = Matrix(F.R)
            R = [R; zeros(size(H, 1) - size(R, 1), size(H, 2))]
            push!(Q, v / H[initer+1, initer])
            normr = abs(P[1, initer+1] * QTb[1])
            resvec[(outiter-1)*inner+initer+1] = normr
            normr_act = normr

            if normr <= tolg || stag >= maxstagsteps || moresteps > 0
                y = R[1:initer, 1:initer] \ (P[:, 1:initer]' * QTb)  # least squares soln
                additive = _chebop_qcomb(Q, y, initer)               # new part of solution
                if norm(additive) < eps() * norm(u)
                    stag += 1
                else
                    stag = 0
                end
                um = u + additive
                r = g - T(um)
                normr_act = norm(r)
                resvec[(outiter-1)*inner+initer+1] = normr_act

                if normr_act <= normrmin
                    normrmin = normr_act
                    imin = outiter
                    jmin = initer
                    umin = um
                    minupdated = true
                end

                if normr_act <= tolg
                    u = um
                    flag = 0
                    iter = [outiter, initer]
                    break
                else
                    if stag >= maxstagsteps && moresteps == 0
                        stag = 0
                    end
                    moresteps += 1
                    if moresteps >= maxmsteps
                        if !warned
                            cheb_warn("chebop:gmres:tooSmallTolerance",
                                      "The tolerance is probably too small.")
                        end
                        flag = 3
                        iter = [outiter, initer]
                        break
                    end
                end
            end

            if normr_act <= normrmin
                normrmin = normr_act
                imin = outiter
                jmin = initer
                minupdated = true
            end

            if stag >= maxstagsteps
                flag = 3
                break
            end
        end         # ends inner loop

        if flag != 0
            idx = minupdated ? jmin : initer
            y = R[1:idx, 1:idx] \ (P[:, 1:idx]' * QTb)   # least squares soln
            additive = _chebop_qcomb(Q, y, idx)
            u = u + additive
            umin = u
            r = g - T(u)
            normr_act = norm(r)
        end

        if normr_act <= normrmin
            umin = u
            normrmin = normr_act
            imin = outiter
            jmin = initer
        end

        if flag == 3
            break
        end
        if normr_act <= tolg
            flag = 0
            iter = [outiter, initer]
            break
        end
        minupdated = false
    end         # ends outer loop

    # Returned solution is that with minimum residual
    if flag == 0
        relres = normr_act / n2g
    else
        u = umin
        iter = [imin, jmin]
        relres = normr_act / n2g
    end

    # Undo the preconditioning and add the particular solution:
    u = R1(u) + z

    # Truncate the zeros from resvec
    resvec = resvec[1:(outiter-1)*inner+initer+1]
    if flag == 2 && initer != 0
        resvec = resvec[1:end-1]
    end

    out = (u, flag, relres, iter, resvec)
    return nargout <= 1 ? u : out[1:nargout]
end

# MATLAB [P, R] = qr(H) (full): P square orthogonal.
function _chebop_fullQ(H, F)
    m = size(H, 1)
    return F.Q * Matrix{Float64}(I, m, m)
end

# Q(:, 1:n) * y for a quasimatrix stored as a vector of CHEBFUNs.
function _chebop_qcomb(Q, y, n)
    out = y[1] * Q[1]
    for k in 2:n
        out = out + y[k] * Q[k]
    end
    return out
end

"""
    u = pcg(N, f[, tol[, maxit[, R1[, R2[, u0]]]]])
    u, flag, relres, iter, resvec = pcg(N, f, ...; nargout = 5)

Port of CHEBOP/PCG: preconditioned conjugate gradients for the self-adjoint,
uniformly elliptic second-order ODE `-(a(x) u')' + c(x) u = f` with
Dirichlet boundary conditions (given as numbers in N.lbc / N.rbc), with the
indefinite integral as preconditioner.
"""
function pcg(L::ChebOp, f, tol = nothing, maxit = nothing, R1 = nothing, R2 = nothing,
             u0 = nothing, varargin...; nargout::Int = 1)
    Lop, left_bc, right_bc = _chebop_krylovSetup(L, "PCG",
        "PCG only supports Dirichlet boundary conditions.")

    # Norm of righthand side function:
    n2f = norm(f, 2)
    dom = domain(f)

    if _isemptyval(tol)
        tol = cheboppref().bvpTol
    end
    warned = false
    if tol <= eps()
        cheb_warn("chebop:pcg:tooSmallTolerance", "Input tol is smaller than eps.")
        warned = true
        tol = eps()
    elseif tol >= 1
        cheb_warn("chebop:pcg:tooBigTolerance", "Input tol is bigger than 1.")
        warned = true
        tol = 1 - eps()
    end
    if _isemptyval(maxit)
        maxit = cheboppref().maxIter
    end
    maxit = Int(maxit)

    # Preconditioners:
    if _isemptyval(R1)
        R1 = u -> cumsum(u)
    else
        cheb_error("chebop:pcg:OnlyDefaultPreconditionerAllowed",
                   "Only the default preconditioner is allowed.")
    end
    if _isemptyval(R2)
        R2 = u -> sum(u) - cumsum(u)
    end
    Pi = g -> g - mean(g)

    # Convert the operator to the form -(a u')' + c u:
    x = chebfun(t -> t, dom)
    c = Lop(x, 1 + 0 * x)
    if minimum(c) < -tol
        cheb_warn("Chebfun:chebop:pcg:Eigenvalues",
                  "Does the differential operator have nonnegative eigenvalues?")
    end
    a = -Lop(x, x .^ 2 / 2) - (-Lop(x, x) + c .* x) .* x + c .* (x .^ 2 / 2)
    if minimum(a) < -tol
        cheb_warn("Chebfun:chebop:pcg:elliptic",
                  "Is the differential operator uniformly elliptic?")
    end
    Lfun = v -> -diff(a .* diff(v)) + c .* v
    T = v -> Pi(R2(Lfun(R1(v))))

    # Initial guess:
    if !_isemptyval(u0)
        if !domainCheck(f, u0)
            cheb_error("chebop:pcg:WrongInitGuessDomain",
                       "The initial guess has the wrong domain.")
        end
        u = u0
        Tu = T(u)
    else
        u = 0 * f
        Tu = u
    end

    # Deal with the boundary conditions:
    g, z = _chebop_krylovRHS(f, x, dom, Lfun, R1, R2, Pi, left_bc, right_bc, tol)

    # Initialise:
    flag = 1
    umin = u                         # Iterate which has minimal residual so far
    imin = 0                         # Iteration at which xmin was computed
    tolf = tol * norm(g, 2)          # Relative tolerance.
    r = g - Tu
    p = r
    normr = norm(r, 2)               # Norm of residual
    normr_act = normr
    iter = 0

    if normr <= tolf
        flag = 0
        relres = normr / n2f
        iter = 0
        resvec = [normr]
        u = R1(Pi(u))
        out = (u, flag, relres, iter, resvec)
        return nargout <= 1 ? u : out[1:nargout]
    end

    resvec = zeros(maxit + 1)    # Preallocate vector for norm of residuals
    resvec[1] = normr            # resvec(1) = norm(R2(f)-T(u0),2)
    normrmin = normr             # Norm of minimum residual
    stag = 0                     # stagnation of the method
    moresteps = 0
    maxmsteps = 5
    maxstagsteps = 3

    rho = innerProduct(r, r)
    ii = 0
    for it in 1:maxit
        ii = it
        Lp = T(p)
        alpha = rho ./ innerProduct(p, Lp)
        u = u + alpha * p
        r = r - alpha * Lp
        rho_new = innerProduct(r, r)
        beta = rho_new / rho
        p = r + beta * p
        rho = rho_new

        if rho == 0 || isinf(rho)
            flag = 4   # Scalar quantity too small or too large
            normr_act = sqrt(rho)
            break
        end
        if isinf(alpha)
            flag = 4   # Scalar quantity too small or too large
            break
        end
        if beta == 0 || isinf(beta)
            flag = 4   # Scalar quantity too small or too large
            break
        end

        # Check for stagnation of the method
        if norm(p) * abs(alpha) < eps() * norm(u)
            stag += 1
        else
            stag = 0
        end

        normr = sqrt(rho)
        normr_act = normr
        resvec[ii+1] = normr

        # Check for convergence:
        if normr <= tolf || stag >= maxstagsteps || moresteps > 0
            r = g - T(u)
            normr_act = norm(r)
            resvec[ii+1] = normr_act
            if normr_act <= tolf
                flag = 0     # successfully converged
                iter = ii
                break
            else
                if stag >= maxstagsteps && moresteps == 0
                    stag = 0
                end
                moresteps += 1
                if moresteps >= maxmsteps
                    if !warned
                        cheb_warn("chebop:pcg:tooSmallTolerance",
                                  "The tolerance is probably too small.")
                    end
                    flag = 3
                    iter = ii
                    break
                end
            end
        end

        # Update the minimal residual quantities:
        if normr_act < normrmin
            normrmin = normr_act
            umin = u
            imin = ii
        end

        if stag >= maxstagsteps
            flag = 3     # PCG convergence has stagnated.
            break
        end
    end

    # Returned solution is that with minimum residual
    if flag == 0
        relres = normr_act / n2f
    else
        r_comp = g - T(umin)
        if norm(r_comp) <= normr_act
            u = umin
            iter = imin
            relres = norm(r_comp) / n2f
        else
            iter = ii
            relres = normr_act / n2f
        end
    end

    # Undo the preconditioning and add the particular solution:
    u = R1(u) + z

    # Truncate the zeros from resvec
    if flag <= 1 || flag == 3
        resvec = resvec[1:ii+1]
    else
        resvec = resvec[1:ii]
    end

    out = (u, flag, relres, iter, resvec)
    return nargout <= 1 ? u : out[1:nargout]
end

"""
    u = minres(N, f[, tol[, maxit[, R1[, R2[, u0]]]]])
    u, flag, relres, iter, resvec = minres(N, f, ...; nargout = 5)

Port of CHEBOP/MINRES: preconditioned MINRES for the self-adjoint second-order
ODE `-(a(x) u')' + c(x) u = f` with Dirichlet boundary conditions (given as
numbers in N.lbc / N.rbc), with the indefinite integral as preconditioner.
"""
function minres(L::ChebOp, f, tol = nothing, maxit = nothing, R1 = nothing, R2 = nothing,
                u0 = nothing, varargin...; nargout::Int = 1)
    Lop, left_bc, right_bc = _chebop_krylovSetup(L, "MINRES",
        "Currently, we require Dirichlet boundary conditions.")

    # Norm of righthand side function:
    n2f = norm(f, 2)
    n = length(f)
    dom = domain(f)

    # Convert the operator to the form -(a u')' + c u:
    x = chebfun(t -> t)
    c = Lop(x, 1 + 0 * x)
    a = -Lop(x, x .^ 2 / 2) - (-Lop(x, x) + c .* x) .* x + c .* (x .^ 2 / 2)
    Lfun = v -> -diff(a .* diff(v)) + c .* v

    if _isemptyval(tol)
        tol = cheboppref().bvpTol
    end
    warned = false
    if tol <= eps()
        cheb_warn("chebop:pcg:tooSmallTolerance", "Input tol is smaller than eps.")
        warned = true
        tol = eps()
    elseif tol >= 1
        cheb_warn("chebop:pcg:tooBigTolerance", "Input tol is bigger than 1.")
        warned = true
        tol = 1 - eps()
    end
    if _isemptyval(maxit)
        maxit = cheboppref().maxIter
    end
    maxit = Int(maxit)

    # Preconditioners:
    if _isemptyval(R1)
        R1 = u -> cumsum(u)
    else
        cheb_error("chebop:pcg:OnlyDefaultPreconditionerAllowed",
                   "Only the default preconditioner is allowed.")
    end
    if _isemptyval(R2)
        R2 = u -> sum(u) - cumsum(u)
    else
        cheb_error("chebop:pcg:OnlyDefaultPreconditionerAllowed",
                   "Only the default preconditioner is allowed.")
    end
    Pi = g -> g - mean(g)
    x = chebfun(t -> t, dom)
    T = v -> Pi(R2(Lfun(R1(v))))

    # Initial guess:
    if !_isemptyval(u0)
        if !domainCheck(f, u0)
            cheb_error("chebop:pcg:WrongInitGuessDomain",
                       "The initial guess has the wrong domain.")
        end
        u = u0
        Tu = T(u)
    else
        u = 0 * f
        Tu = u
    end
    if !isempty(varargin)
        cheb_error("chebop:minres:TooManyInputs", "Too many input arguments.")
    end

    # Deal with the boundary conditions:
    g, z = _chebop_krylovRHS(f, x, dom, Lfun, R1, R2, Pi, left_bc, right_bc, tol)

    # Initialise:
    flag = 1
    iter = 0
    umin = u                         # Iterate which has minimal residual so far
    imin = 0                         # Iteration at which xmin was computed
    tolg = tol * normest(g)          # Relative tolerance
    r = g - Tu
    normr = norm(r, 2)               # Norm of residual
    normr_act = normr

    _ret(u, flag, relres, iter, resvec) =
        nargout <= 1 ? u : (u, flag, relres, iter, resvec)[1:nargout]

    if normr <= tolg                 # Initial guess is a good enough solution
        flag = 0
        relres = normr / n2f
        resvec = [normr]
        u = R1(Pi(u))
        return _ret(u, flag, relres, iter, resvec)
    end

    resvec = zeros(maxit + 1)        # Preallocate vector for MINRES residuals
    resvec[1] = normr                # resvec(1) = norm(b-A*x0)
    normrmin = normr                 # Norm of minimum residual

    vold = r
    v = vold
    beta1 = innerProduct(vold, v)
    if beta1 <= 0
        flag = 5
        relres = normr / n2f
        resvec = resvec[1:1]
        u = R1(Pi(u))
        return _ret(u, flag, relres, iter, resvec)
    end
    beta1 = sqrt(beta1)
    snprod = beta1
    vv = v / beta1
    v = T(vv)
    Amvv = v
    alpha = innerProduct(vv, v)
    v = v - (alpha / beta1) * vold
    numer = innerProduct(vv, v)
    denom = innerProduct(vv, vv)
    v = v - (numer / denom) * vv
    volder = vold
    vold = v
    betaold = beta1
    beta = innerProduct(v, v)
    if beta < 0
        flag = 5
        relres = normr / n2f
        resvec = resvec[1:1]
        u = R1(Pi(u))
        return _ret(u, flag, relres, iter, resvec)
    end
    iter = 1
    beta = sqrt(beta)
    gammabar = alpha
    epsilon = 0.0
    deltabar = beta
    gamma = sqrt(gammabar^2 + beta^2)
    mold = chebfun(0)
    Amold = mold
    m = vv / gamma
    Am = Amvv / gamma
    cs = gammabar / gamma
    sn = beta / gamma
    u = u + snprod * cs * m
    snprod = snprod * sn
    normr = abs(snprod)
    resvec[2] = normr

    if normr <= tolg
        flag = 0
        relres = normr / n2f
        resvec = resvec[1:2]
        u = R1(Pi(u))
        return _ret(u, flag, relres, iter, resvec)
    end

    stag = 0                          # stagnation of the method
    moresteps = 0
    maxmsteps = min(floor(Int, n / 50), 5, n - maxit)
    maxstagsteps = 3

    ii = 1
    for it in 2:maxit
        ii = it
        vv = v * (1 / beta)
        v = T(vv)
        Amolder = Amold
        Amold = Am
        Am = v
        v = v - (beta / betaold) * volder
        alpha = innerProduct(vv, v)
        v = v - (alpha / beta) * vold
        volder = vold
        vold = v
        betaold = beta
        beta = innerProduct(v, v)
        if beta < 0
            flag = 5
            break
        end
        beta = sqrt(beta)
        delta = cs * deltabar + sn * alpha
        molder = mold
        mold = m
        m = vv - delta * mold - epsilon * molder
        Am = Am - delta * Amold - epsilon * Amolder
        gammabar = sn * deltabar - cs * alpha
        epsilon = sn * beta
        deltabar = -cs * beta
        gamma = sqrt(gammabar^2 + beta^2)
        m = m / gamma
        Am = Am / gamma
        cs = gammabar / gamma
        sn = beta / gamma
        # Check for stagnation of the method
        if snprod * cs == 0 || abs(snprod * cs) * norm(m) < eps() * norm(u)
            stag += 1
        else
            stag = 0
        end
        u = u + (snprod * cs) * m
        snprod = snprod * sn
        normr = abs(snprod)
        resvec[ii+1] = normr

        if normr <= tolg || stag >= maxstagsteps || moresteps > 0
            r = g - T(u)
            normr_act = norm(r)
            resvec[ii+1] = normr_act
            if normr_act <= tolg
                flag = 0
                iter = ii
                break
            else
                if stag >= maxstagsteps && moresteps == 0
                    stag = 0
                end
                moresteps += 1
                if moresteps >= maxmsteps
                    if !warned
                        cheb_warn("chebop:minres:tooSmallTolerance",
                                  "The tolerance is probably too small.")
                    end
                    flag = 3
                    iter = ii
                    break
                end
            end
        end

        if normr < normrmin        # update minimal norm quantities
            normrmin = normr
            umin = u
            imin = ii
        end

        if stag >= maxstagsteps    # 3 iterates are the same
            flag = 3
            break
        end
    end

    # Returned solution is that with minimum residual
    if flag == 0
        relres = normr_act / n2f
    else
        r_comp = g - T(u)
        if norm(r_comp) <= normr_act
            u = umin
            iter = imin
            relres = norm(r_comp) / n2f
        else
            iter = ii
            relres = normr_act / n2f
        end
    end

    # Undo the preconditioning and add the particular solution:
    u = R1(u) + z

    # Truncate the zeros from resvec
    if flag <= 1 || flag == 3
        resvec = resvec[1:ii+1]
    else
        resvec = resvec[1:ii]
    end
    return _ret(u, flag, relres, iter, resvec)
end

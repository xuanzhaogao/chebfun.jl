# Boundary value problem solvers: bvpinit, bvp4c, bvp5c.
#
# bvp4c: Kierzenka & Shampine, "A BVP solver based on residual control and
#   the MATLAB PSE", ACM TOMS 27 (2001): 3-stage Lobatto IIIA collocation
#   (Simpson's method) giving a C1 cubic, damped Newton iteration for the
#   collocation equations, control of the residual of the cubic in each
#   subinterval (5-point Lobatto quadrature) relative to RelTol, and mesh
#   refinement/coarsening based on the residual.
# bvp5c: Kierzenka & Shampine, "A BVP solver that controls residual and
#   error", JNAIAM 3 (2008): 4-stage Lobatto IIIA collocation (a C1 quartic
#   that is 5th order accurate uniformly), with control of an estimate of
#   the true error relative to RelTol (|y| + AbsTol/RelTol scaling).
#
# Problem: y' = odefun(x, y[, p]),  bcfun(ya, yb[, p]) = 0, with optional
# unknown parameters p (given in solinit.parameters).

"""
    solinit = bvpinit(x, yinit)
    solinit = bvpinit(x, yinit, parameters)

MATLAB-compatible `bvpinit`: initial guess for [`bvp4c`](@ref) /
[`bvp5c`](@ref) on the mesh `x` (increasing or decreasing).  `yinit` is a
constant vector or a function `x -> y` (vector).  Returns an `MStruct` with
fields `solver = "bvpinit"`, `x` (1 x N Matrix), `y` (n x N), `yinit` and
`parameters` (if given).
"""
Base.@nospecializeinfer function bvpinit(x, @nospecialize(yinit), parameters = nothing)
    xv = Vector{Float64}(vec(collect(x)))
    N = length(xv)
    N >= 2 || cheb_error("MATLAB:bvpinit:XNotEnoughPoints",
        "The initial mesh must contain at least two points.")
    xv[1] == xv[end] && cheb_error("MATLAB:bvpinit:XSameEndPoints",
        "The entries of x must satisfy a = x(1) ~= x(end) = b.")
    if yinit isa Function
        y1 = _bvp_col(yinit(xv[1]))
        Y = zeros(eltype(y1), length(y1), N)
        Y[:, 1] = y1
        for i in 2:N
            Y[:, i] = _bvp_col(yinit(xv[i]))
        end
    else
        y1 = _bvp_col(yinit)
        Y = repeat(reshape(y1, :, 1), 1, N)
    end
    sol = MStruct()
    sol.solver = "bvpinit"
    sol.x = reshape(xv, 1, :)
    sol.y = Y
    if parameters !== nothing
        sol.parameters = Vector{Float64}(vec(collect(parameters)))
    end
    sol.yinit = yinit
    return sol
end

_bvp_col(v::Number) = [float(v)]
_bvp_col(v::AbstractArray) = float.(vec(collect(v)))
_bvp_col(v::Tuple) = [float(x) for x in v]

# ----------------------------------------------------------------- problem --

mutable struct _BVPProblem
    f::Any            # (x, y, p) -> Vector
    bc::Any           # (ya, yb, p) -> Vector
    n::Int
    npar::Int
    nODE::Int
    nBC::Int
    fjac::Any         # analytic Jacobian or nothing
    bcjac::Any
    threshold::Vector{Float64}
    rtol::Float64
end

Base.@nospecializeinfer function _bvp_problem(@nospecialize(odefun), @nospecialize(bcfun), n, npar, options, rtol, atol)
    fjac = bvpget(options, "FJacobian", nothing)
    bcjac = bvpget(options, "BCJacobian", nothing)
    thr = length(atol) == 1 ? fill(atol[1] / rtol, n) : atol ./ rtol
    P = _BVPProblem(nothing, nothing, n, npar, 0, 0, fjac, bcjac, thr, rtol)
    if npar == 0
        P.f = (x, y, p) -> (P.nODE += 1; _bvp_col(odefun(x, y)))
        P.bc = (ya, yb, p) -> (P.nBC += 1; _bvp_col(bcfun(ya, yb)))
    else
        P.f = (x, y, p) -> (P.nODE += 1; _bvp_col(odefun(x, y, p)))
        P.bc = (ya, yb, p) -> (P.nBC += 1; _bvp_col(bcfun(ya, yb, p)))
    end
    return P
end

# Jacobian of f w.r.t. y (n x n) and p (n x npar) at (x, y)
function _bvp_dfdy(P::_BVPProblem, x, y, p, fxy)
    n, npar = P.n, P.npar
    if P.fjac !== nothing
        J = P.fjac isa Function ? (npar == 0 ? P.fjac(x, y) : P.fjac(x, y, p)) : P.fjac
        if J isa Tuple
            Jy = _bvp_mat(J[1], n, n)
            Jp = npar > 0 ? (length(J) > 1 ? _bvp_mat(J[2], n, npar) : _bvp_fdp(P, x, y, p, fxy)) : zeros(n, 0)
        else
            Jy = _bvp_mat(J, n, n)
            Jp = npar > 0 ? _bvp_fdp(P, x, y, p, fxy) : zeros(n, 0)
        end
        return Jy, Jp
    end
    Jy = zeros(n, n)
    yd = copy(y)
    for j in 1:n
        del = sqrt(eps()) * max(abs(y[j]), P.threshold[j] * P.rtol, 1e-8)
        del = (y[j] + del) - y[j]
        yd[j] = y[j] + del
        Jy[:, j] = (P.f(x, yd, p) .- fxy) ./ del
        yd[j] = y[j]
    end
    Jp = npar > 0 ? _bvp_fdp(P, x, y, p, fxy) : zeros(n, 0)
    return Jy, Jp
end

function _bvp_fdp(P::_BVPProblem, x, y, p, fxy)
    Jp = zeros(P.n, P.npar)
    pd = copy(p)
    for j in 1:P.npar
        del = sqrt(eps()) * max(abs(p[j]), 1.0)
        del = (p[j] + del) - p[j]
        pd[j] = p[j] + del
        Jp[:, j] = (P.f(x, y, pd) .- fxy) ./ del
        pd[j] = p[j]
    end
    return Jp
end

_bvp_mat(J::Number, m, n) = fill(Float64(J), m, n)
_bvp_mat(J::AbstractMatrix, m, n) = Matrix{Float64}(J)
_bvp_mat(J::AbstractVector, m, n) = reshape(Vector{Float64}(J), m, n)

# Jacobians of the boundary conditions
function _bvp_dbc(P::_BVPProblem, ya, yb, p, bcv)
    n, npar = P.n, P.npar
    nb = length(bcv)
    if P.bcjac !== nothing
        J = P.bcjac isa Function ? (npar == 0 ? P.bcjac(ya, yb) : P.bcjac(ya, yb, p)) : P.bcjac
        Ja = _bvp_mat(J[1], nb, n)
        Jb = _bvp_mat(J[2], nb, n)
        Jp = npar > 0 ? (length(J) > 2 ? _bvp_mat(J[3], nb, npar) : _bvp_dbcp(P, ya, yb, p, bcv)) : zeros(nb, 0)
        return Ja, Jb, Jp
    end
    Ja = zeros(nb, n); Jb = zeros(nb, n)
    yd = copy(ya)
    for j in 1:n
        del = sqrt(eps()) * max(abs(ya[j]), 1e-8 + P.threshold[j] * P.rtol)
        del = (ya[j] + del) - ya[j]
        yd[j] = ya[j] + del
        Ja[:, j] = (P.bc(yd, yb, p) .- bcv) ./ del
        yd[j] = ya[j]
    end
    yd = copy(yb)
    for j in 1:n
        del = sqrt(eps()) * max(abs(yb[j]), 1e-8 + P.threshold[j] * P.rtol)
        del = (yb[j] + del) - yb[j]
        yd[j] = yb[j] + del
        Jb[:, j] = (P.bc(ya, yd, p) .- bcv) ./ del
        yd[j] = yb[j]
    end
    Jp = npar > 0 ? _bvp_dbcp(P, ya, yb, p, bcv) : zeros(nb, 0)
    return Ja, Jb, Jp
end

function _bvp_dbcp(P::_BVPProblem, ya, yb, p, bcv)
    Jp = zeros(length(bcv), P.npar)
    pd = copy(p)
    for j in 1:P.npar
        del = sqrt(eps()) * max(abs(p[j]), 1.0)
        del = (p[j] + del) - p[j]
        pd[j] = p[j] + del
        Jp[:, j] = (P.bc(ya, yb, pd) .- bcv) ./ del
        pd[j] = p[j]
    end
    return Jp
end

# -------------------------------------------------- Hermite interpolation --

# cubic Hermite on [x1, x2] (bvp4c continuous solution) and its derivative
function _bvp_hermite3(xx, x1, y1, x2, y2, yp1, yp2)
    h = x2 - x1
    s = (xx - x1) / h
    s2 = s * s
    s3 = s2 * s
    slope = (y2 .- y1) ./ h
    c = 3 .* slope .- 2 .* yp1 .- yp2
    d = yp1 .+ yp2 .- 2 .* slope
    S = y1 .+ h .* (s .* yp1 .+ s2 .* c .+ s3 .* d)
    Sp = yp1 .+ 2 .* s .* c .+ 3 .* s2 .* d
    return S, Sp
end

# quartic with values y1, ymid, y2 and slopes yp1, yp2 (bvp5c solution)
function _bvp_hermite4(xx, x1, y1, x2, y2, yp1, yp2, ymid)
    h = x2 - x1
    s = (xx - x1) / h
    # u(s) = y1 + h*yp1*s + a s^2 + b s^3 + c s^4 with
    # u(1) = y2, u'(1) = h*yp2, u(1/2) = ymid
    r1 = y2 .- y1 .- h .* yp1                     # a + b + c
    r2 = h .* yp2 .- h .* yp1                     # 2a + 3b + 4c
    r3 = ymid .- y1 .- (h / 2) .* yp1             # a/4 + b/8 + c/16
    # solve the 3x3 system (same for every component)
    #   [1 1 1; 2 3 4; 1/4 1/8 1/16] [a; b; c] = [r1; r2; r3]
    a = -5 .* r1 .+ r2 .+ 16 .* r3
    b = 14 .* r1 .- 3 .* r2 .- 32 .* r3
    c = -8 .* r1 .+ 2 .* r2 .+ 16 .* r3
    S = y1 .+ h .* yp1 .* s .+ a .* s^2 .+ b .* s^3 .+ c .* s^4
    Sp = yp1 .+ (2 .* a .* s .+ 3 .* b .* s^2 .+ 4 .* c .* s^3) ./ h
    return S, Sp
end

function _bvp_deval(sol::MStruct, xv::Vector{Float64}, idx, nargout::Int)
    x = vec(sol.x)
    Y = sol.y
    n, N = size(Y)
    sel = idx === nothing ? (1:n) : Int.(vec(collect(idx)))
    S = zeros(length(sel), length(xv))
    SP = zeros(length(sel), length(xv))
    is5 = sol.solver == "bvp5c"
    YP = is5 ? sol.idata.yp : sol.yp
    tdir = sign(x[end] - x[1])
    for (k, xx) in enumerate(xv)
        if tdir * (xx - x[1]) < 0 || tdir * (xx - x[end]) > 0
            cheb_error("MATLAB:deval:SolOutsideInterval",
                "Attempting to evaluate the solution outside the interval " *
                "[$(x[1]), $(x[end])] where it is defined.")
        end
        i = xx == x[end] ? N - 1 : _deval_find(x, xx, tdir)
        if is5
            s, sp = _bvp_hermite4(xx, x[i], Y[:, i], x[i+1], Y[:, i+1], YP[:, i], YP[:, i+1],
                                  sol.idata.ymid[:, i])
        else
            s, sp = _bvp_hermite3(xx, x[i], Y[:, i], x[i+1], Y[:, i+1], YP[:, i], YP[:, i+1])
        end
        if xx == x[i]
            s = Y[:, i]; sp = YP[:, i]
        elseif xx == x[i+1]
            s = Y[:, i+1]; sp = YP[:, i+1]
        end
        S[:, k] = s[sel]
        SP[:, k] = sp[sel]
    end
    return nargout > 1 ? (S, SP) : S
end

# ---------------------------------------------------------- Newton solver --

# Damped Newton iteration for G(u) = 0 with Jacobian J(u) (sparse), with
# natural-monotonicity line search.  `scale(u)` gives weights for the
# convergence test.  Returns (u, converged).
function _bvp_newton(G, Jfun, u, scale, rtol; maxit = 20, maxprobes = 6)
    g = G(u)
    for it in 1:maxit
        J = Jfun(u, g)
        F = lu(J; check = false)
        issuccess(F) || cheb_error("MATLAB:bvp4c:SingJac",
            "Unable to solve the collocation equations -- a singular Jacobian encountered.")
        du = -(F \ g)
        w = scale(u)
        nrm = norm(du ./ w, Inf)
        lam = 1.0
        accepted = false
        unew = u
        gnew = g
        for probe in 1:maxprobes
            unew = u .+ lam .* du
            gnew = G(unew)
            dnew = F \ gnew                       # simplified Newton correction
            if norm(dnew ./ w, Inf) <= (1 - lam / 2) * nrm || nrm <= 1e-1 * rtol
                accepted = true
                break
            end
            lam /= 2
        end
        u = unew
        g = gnew
        if nrm * lam <= 1e-3 * rtol || (accepted && lam == 1 && nrm <= 0.1 * rtol)
            # one more cheap correction for accuracy
            u = u .- (F \ g)
            g = G(u)
            return u, g, true
        end
        accepted || return u, g, false
    end
    return u, g, false
end

# ----------------------------------------------------------------- bvp4c ----

function _bvp4c_collocation(P::_BVPProblem, x, Y, p)
    n, N = size(Y)
    F = zeros(n, N)
    for i in 1:N
        F[:, i] = P.f(x[i], Y[:, i], p)
    end
    Ym = zeros(n, N - 1)
    Fm = zeros(n, N - 1)
    Phi = zeros(n, N - 1)
    for i in 1:N-1
        h = x[i+1] - x[i]
        Ym[:, i] = (Y[:, i] .+ Y[:, i+1]) ./ 2 .- (h / 8) .* (F[:, i+1] .- F[:, i])
        Fm[:, i] = P.f(x[i] + h / 2, Ym[:, i], p)
        Phi[:, i] = Y[:, i+1] .- Y[:, i] .- (h / 6) .* (F[:, i] .+ 4 .* Fm[:, i] .+ F[:, i+1])
    end
    return F, Ym, Fm, Phi
end

function _bvp4c_solve(P::_BVPProblem, x::Vector{Float64}, Y0::Matrix{Float64}, p0::Vector{Float64})
    n, N = size(Y0)
    npar = P.npar
    nu = n * N + npar
    unpack(u) = (reshape(u[1:n*N], n, N), u[n*N+1:end])
    function G(u)
        Y, p = unpack(u)
        bcv = P.bc(Y[:, 1], Y[:, N], p)
        _, _, _, Phi = _bvp4c_collocation(P, x, Y, p)
        return vcat(bcv, vec(Phi))
    end
    function Jfun(u, g)
        Y, p = unpack(u)
        bcv = g[1:n+npar]
        I_ = Int[]; J_ = Int[]; V_ = Float64[]
        addblock!(r0, c0, B) = for jj in axes(B, 2), ii in axes(B, 1)
            B[ii, jj] == 0 && continue
            push!(I_, r0 + ii); push!(J_, c0 + jj); push!(V_, B[ii, jj])
        end
        Ja, Jb, Jbp = _bvp_dbc(P, Y[:, 1], Y[:, N], p, bcv)
        addblock!(0, 0, Ja)
        addblock!(0, n * (N - 1), Jb)
        npar > 0 && addblock!(0, n * N, Jbp)
        F = zeros(n, N)
        Jy = Vector{Matrix{Float64}}(undef, N)
        Jp = Vector{Matrix{Float64}}(undef, N)
        for i in 1:N
            F[:, i] = P.f(x[i], Y[:, i], p)
            Jy[i], Jp[i] = _bvp_dfdy(P, x[i], Y[:, i], p, F[:, i])
        end
        Id = Matrix{Float64}(I, n, n)
        for i in 1:N-1
            h = x[i+1] - x[i]
            ym = (Y[:, i] .+ Y[:, i+1]) ./ 2 .- (h / 8) .* (F[:, i+1] .- F[:, i])
            fm = P.f(x[i] + h / 2, ym, p)
            Jm, Jmp = _bvp_dfdy(P, x[i] + h / 2, ym, p, fm)
            dmi = Id ./ 2 .+ (h / 8) .* Jy[i]
            dmi1 = Id ./ 2 .- (h / 8) .* Jy[i+1]
            Bi = -Id .- (h / 6) .* (Jy[i] .+ 4 .* (Jm * dmi))
            Bi1 = Id .- (h / 6) .* (Jy[i+1] .+ 4 .* (Jm * dmi1))
            r0 = n + npar + (i - 1) * n
            addblock!(r0, (i - 1) * n, Bi)
            addblock!(r0, i * n, Bi1)
            if npar > 0
                dmp = -(h / 8) .* (Jp[i+1] .- Jp[i])
                Bp = -(h / 6) .* (Jp[i] .+ 4 .* (Jmp .+ Jm * dmp) .+ Jp[i+1])
                addblock!(r0, n * N, Bp)
            end
        end
        return sparse(I_, J_, V_, nu, nu)
    end
    scale(u) = begin
        Y, p = unpack(u)
        w = [max(abs(Y[k, i]), P.threshold[k]) for k in 1:n, i in 1:N]
        vcat(vec(w), max.(abs.(p), 1.0))
    end
    u0 = vcat(vec(Y0), p0)
    u, g, ok = _bvp_newton(G, Jfun, u0, scale, P.rtol)
    Y, p = unpack(u)
    return Y, p, ok
end

# residual norms of the cubic in each subinterval (5-point Lobatto rule)
function _bvp4c_residual(P::_BVPProblem, x, Y, p)
    n, N = size(Y)
    F, Ym, Fm, Phi = _bvp4c_collocation(P, x, Y, p)
    res = zeros(N - 1)
    sq = sqrt(21) / 14
    for i in 1:N-1
        h = x[i+1] - x[i]
        acc = 0.0
        for (s, wgt) in ((0.5 - sq, 49 / 90), (0.5 + sq, 49 / 90))
            xx = x[i] + s * h
            S, Sp = _bvp_hermite3(xx, x[i], Y[:, i], x[i+1], Y[:, i+1], F[:, i], F[:, i+1])
            fx = P.f(xx, S, p)
            r = (Sp .- fx) ./ max.(abs.(fx), P.threshold)
            acc += wgt * dot(r, r)
        end
        rm = (3 / (2h)) .* Phi[:, i] ./ max.(abs.(Fm[:, i]), P.threshold)
        acc += (32 / 45) * dot(rm, rm)
        res[i] = sqrt(abs(h / 2) * acc)
    end
    return res, F
end

# ----------------------------------------------------------------- bvp5c ----

const _LOB4_C = [0.0, (5 - sqrt(5)) / 10, (5 + sqrt(5)) / 10, 1.0]
const _LOB4_A = [0.0 0.0 0.0 0.0
                 (11 + sqrt(5)) / 120 (25 - sqrt(5)) / 120 (25 - 13 * sqrt(5)) / 120 (-1 + sqrt(5)) / 120
                 (11 - sqrt(5)) / 120 (25 + 13 * sqrt(5)) / 120 (25 + sqrt(5)) / 120 (-1 - sqrt(5)) / 120
                 1 / 12 5 / 12 5 / 12 1 / 12]

# Unknowns: y at the mesh (n x N), internal stages Y2, Y3 (n x (N-1) each), p.
function _bvp5c_solve(P::_BVPProblem, x::Vector{Float64}, Y0::Matrix{Float64},
                      S20::Matrix{Float64}, S30::Matrix{Float64}, p0::Vector{Float64})
    n, N = size(Y0)
    npar = P.npar
    nY = n * N
    nS = n * (N - 1)
    nu = nY + 2nS + npar
    c = _LOB4_C
    A = _LOB4_A
    unpack(u) = (reshape(u[1:nY], n, N), reshape(u[nY+1:nY+nS], n, N - 1),
                 reshape(u[nY+nS+1:nY+2nS], n, N - 1), u[nY+2nS+1:end])
    # residual: [bc; for each interval: (Y2 eq; Y3 eq; y_{i+1} eq)]
    function G(u)
        Y, S2, S3, p = unpack(u)
        out = zeros(nu)
        out[1:n+npar] = P.bc(Y[:, 1], Y[:, N], p)
        F1 = P.f(x[1], Y[:, 1], p)
        for i in 1:N-1
            h = x[i+1] - x[i]
            F2 = P.f(x[i] + c[2] * h, S2[:, i], p)
            F3 = P.f(x[i] + c[3] * h, S3[:, i], p)
            F4 = P.f(x[i+1], Y[:, i+1], p)
            r0 = n + npar + 3n * (i - 1)
            for (j, Sj) in ((2, S2[:, i]), (3, S3[:, i]))
                out[r0+(j-2)*n+1:r0+(j-1)*n] = Sj .- Y[:, i] .-
                    h .* (A[j, 1] .* F1 .+ A[j, 2] .* F2 .+ A[j, 3] .* F3 .+ A[j, 4] .* F4)
            end
            out[r0+2n+1:r0+3n] = Y[:, i+1] .- Y[:, i] .-
                h .* (A[4, 1] .* F1 .+ A[4, 2] .* F2 .+ A[4, 3] .* F3 .+ A[4, 4] .* F4)
            F1 = F4
        end
        return out
    end
    function Jfun(u, g)
        Y, S2, S3, p = unpack(u)
        bcv = g[1:n+npar]
        I_ = Int[]; J_ = Int[]; V_ = Float64[]
        addblock!(r0, c0, B) = for jj in axes(B, 2), ii in axes(B, 1)
            B[ii, jj] == 0 && continue
            push!(I_, r0 + ii); push!(J_, c0 + jj); push!(V_, B[ii, jj])
        end
        Ja, Jb, Jbp = _bvp_dbc(P, Y[:, 1], Y[:, N], p, bcv)
        addblock!(0, 0, Ja)
        addblock!(0, n * (N - 1), Jb)
        npar > 0 && addblock!(0, nY + 2nS, Jbp)
        Id = Matrix{Float64}(I, n, n)
        colY(i) = (i - 1) * n
        colS2(i) = nY + (i - 1) * n
        colS3(i) = nY + nS + (i - 1) * n
        F1 = P.f(x[1], Y[:, 1], p)
        J1, J1p = _bvp_dfdy(P, x[1], Y[:, 1], p, F1)
        for i in 1:N-1
            h = x[i+1] - x[i]
            F2 = P.f(x[i] + c[2] * h, S2[:, i], p)
            J2, J2p = _bvp_dfdy(P, x[i] + c[2] * h, S2[:, i], p, F2)
            F3 = P.f(x[i] + c[3] * h, S3[:, i], p)
            J3, J3p = _bvp_dfdy(P, x[i] + c[3] * h, S3[:, i], p, F3)
            F4 = P.f(x[i+1], Y[:, i+1], p)
            J4, J4p = _bvp_dfdy(P, x[i+1], Y[:, i+1], p, F4)
            r0 = n + npar + 3n * (i - 1)
            for (k, j) in enumerate((2, 3, 4))
                rr = r0 + (k - 1) * n
                # d/dy_i
                B1 = -Id .- (h * A[j, 1]) .* J1
                addblock!(rr, colY(i), B1)
                B2 = -(h * A[j, 2]) .* J2 .+ (j == 2 ? Id : 0 .* Id)
                addblock!(rr, colS2(i), B2)
                B3 = -(h * A[j, 3]) .* J3 .+ (j == 3 ? Id : 0 .* Id)
                addblock!(rr, colS3(i), B3)
                B4 = -(h * A[j, 4]) .* J4 .+ (j == 4 ? Id : 0 .* Id)
                addblock!(rr, colY(i + 1), B4)
                if npar > 0
                    Bp = -h .* (A[j, 1] .* J1p .+ A[j, 2] .* J2p .+ A[j, 3] .* J3p .+ A[j, 4] .* J4p)
                    addblock!(rr, nY + 2nS, Bp)
                end
            end
            F1, J1, J1p = F4, J4, J4p
        end
        return sparse(I_, J_, V_, nu, nu)
    end
    scale(u) = begin
        Y, S2, S3, p = unpack(u)
        wf(M) = [max(abs(M[k, i]), P.threshold[k]) for k in 1:n, i in 1:size(M, 2)]
        vcat(vec(wf(Y)), vec(wf(S2)), vec(wf(S3)), max.(abs.(p), 1.0))
    end
    u0 = vcat(vec(Y0), vec(S20), vec(S30), p0)
    u, g, ok = _bvp_newton(G, Jfun, u0, scale, P.rtol)
    Y, S2, S3, p = unpack(u)
    return Y, S2, S3, p, ok
end

# derivatives at mesh points and values at midpoints of the quartics
function _bvp5c_interp_data(P::_BVPProblem, x, Y, S2, S3, p)
    n, N = size(Y)
    c = _LOB4_C
    YP = zeros(n, N)
    for i in 1:N
        YP[:, i] = P.f(x[i], Y[:, i], p)
    end
    Ymid = zeros(n, N - 1)
    # integrate the cubic through F1..F4 at the Lobatto nodes to s = 1/2
    w = _lob4_weights(0.5)
    for i in 1:N-1
        h = x[i+1] - x[i]
        F2 = P.f(x[i] + c[2] * h, S2[:, i], p)
        F3 = P.f(x[i] + c[3] * h, S3[:, i], p)
        Ymid[:, i] = Y[:, i] .+ h .* (w[1] .* YP[:, i] .+ w[2] .* F2 .+ w[3] .* F3 .+ w[4] .* YP[:, i+1])
    end
    return YP, Ymid
end

# weights w_k(s) = int_0^s L_k(sigma) d sigma for the Lagrange basis on the
# 4 Lobatto nodes
function _lob4_weights(s)
    c = _LOB4_C
    w = zeros(4)
    # Gauss-Legendre with 4 points on [0, s] is exact for the cubics L_k
    gx = [-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526]
    gw = [0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538]
    for k in 1:4
        acc = 0.0
        for (xi, wi) in zip(gx, gw)
            sig = s / 2 * (xi + 1)
            L = 1.0
            for m in 1:4
                m == k && continue
                L *= (sig - c[m]) / (c[k] - c[m])
            end
            acc += wi * L
        end
        w[k] = acc * s / 2
    end
    return w
end

# error estimates of the quartic in each interval: h times the max of the
# scaled residual at a few interior points (the uniform error of the
# collocation solution is about h * residual)
function _bvp5c_errest(P::_BVPProblem, x, Y, YP, Ymid, p)
    n, N = size(Y)
    err = zeros(N - 1)
    for i in 1:N-1
        h = x[i+1] - x[i]
        m = 0.0
        for s in (0.25, 0.75)
            xx = x[i] + s * h
            S, Sp = _bvp_hermite4(xx, x[i], Y[:, i], x[i+1], Y[:, i+1], YP[:, i], YP[:, i+1], Ymid[:, i])
            fx = P.f(xx, S, p)
            r = abs(h) .* abs.(Sp .- fx) ./ max.(abs.(S), P.threshold)
            m = max(m, maximum(r))
        end
        err[i] = _BVP5C_ERRFAC[] * m
    end
    return err
end
# Safety factor of the error estimate (calibrated so that the meshes and the
# accuracy are comparable to MATLAB's bvp5c on its documentation examples).
const _BVP5C_ERRFAC = Ref(5.0)

# ------------------------------------------------------------ mesh update --

# New mesh: subdivide intervals with indicator e_i > rtol into 2 or 3
# pieces, merge triples of intervals with small indicators.  `order` is the
# power with which the indicator scales with h.
function _bvp_newmesh(x, e, rtol, order)
    N = length(x)
    xn = [x[1]]
    i = 1
    while i <= N - 1
        h = x[i+1] - x[i]
        if e[i] > rtol
            nadd = e[i] > 100 * rtol ? 2 : 1
            for j in 1:nadd
                push!(xn, x[i] + j * h / (nadd + 1))
            end
            push!(xn, x[i+1])
            i += 1
        elseif i <= N - 3 && max(e[i], e[i+1], e[i+2]) < rtol
            hnew = (x[i+3] - x[i]) / 2
            hmin = min(abs(x[i+1] - x[i]), abs(x[i+2] - x[i+1]), abs(x[i+3] - x[i+2]))
            pred = max(e[i], e[i+1], e[i+2]) * (abs(hnew) / hmin)^order
            if pred < 0.5 * rtol
                push!(xn, x[i] + hnew)
                push!(xn, x[i+3])
                i += 3
            else
                push!(xn, x[i+1])
                i += 1
            end
        else
            push!(xn, x[i+1])
            i += 1
        end
    end
    return xn
end

# --------------------------------------------------------------- drivers ---

Base.@nospecializeinfer function _bvp_setup(solver, @nospecialize(odefun), @nospecialize(bcfun), solinit, options)
    options === nothing && (options = bvpset())
    x = Vector{Float64}(vec(solinit.x))
    Y = Matrix{Float64}(solinit.y isa AbstractVector ? reshape(solinit.y, :, 1) : solinit.y)
    n, N = size(Y)
    N == length(x) || cheb_error("MATLAB:$solver:SolInitXYMismatch",
        "The dimensions of solinit.x and solinit.y are inconsistent.")
    any(diff(x) .== 0) && cheb_error("MATLAB:$solver:MultipointNotSupported",
        "Multipoint BVPs are not supported by this port.")
    (all(diff(x) .> 0) || all(diff(x) .< 0)) || cheb_error("MATLAB:$solver:MeshNotMonotonic",
        "The entries in solinit.x must increase or decrease.")
    p = isfield(solinit, :parameters) && solinit.parameters !== nothing ?
        Vector{Float64}(vec(collect(solinit.parameters))) : Float64[]
    rtol = Float64(bvpget(options, "RelTol", 1e-3))
    if rtol < 100 * eps()
        cheb_warn("MATLAB:$solver:RelTolIncrease", "RelTol has been increased to $(100*eps()).")
        rtol = 100 * eps()
    end
    atol = _ode_numvec(bvpget(options, "AbsTol", 1e-6))
    Nmax = Int(bvpget(options, "Nmax", floor(Int, 50000 / n)))
    stats = _ode_onoff(bvpget(options, "Stats", "off"))
    P = _bvp_problem(odefun, bcfun, n, length(p), options, rtol, atol)
    # check the BCs size
    nb = length(P.bc(Y[:, 1], Y[:, end], p))
    nb == n + length(p) || cheb_error("MATLAB:$solver:BCfunOuputSize",
        "The boundary condition function should return a column vector of length $(n + length(p)).")
    return x, Y, p, P, rtol, Nmax, stats
end

"""
    sol = bvp4c(odefun, bcfun, solinit, options = nothing)

MATLAB-compatible BVP solver (3-stage Lobatto IIIA collocation with residual
control, Kierzenka & Shampine 2001) for `y' = odefun(x, y)` (or
`odefun(x, y, p)` with unknown parameters `p = solinit.parameters`) subject
to `bcfun(ya, yb) = 0` (or `bcfun(ya, yb, p)`).  Options from
[`bvpset`](@ref): RelTol (1e-3), AbsTol (1e-6), FJacobian, BCJacobian, Nmax,
Stats.  Returns an `MStruct` with fields `solver = "bvp4c"`, `x` (1 x N),
`y`, `yp` (n x N), `stats` (`nmeshpoints, maxres, nODEevals, nBCevals`) and
`parameters`; evaluate it with [`deval`](@ref).  Multipoint BVPs and the
SingularTerm option are not supported.
"""
Base.@nospecializeinfer function bvp4c(@nospecialize(odefun), @nospecialize(bcfun), solinit, options = nothing)
    x, Y, p, P, rtol, Nmax, showstats = _bvp_setup("bvp4c", odefun, bcfun, solinit, options)
    n = P.n
    local F, res
    maxres = Inf
    for iter in 1:100
        Y, p, ok = _bvp4c_solve(P, x, Y, p)
        if !ok
            # refine the mesh by halving every subinterval and try again
            length(x) * 2 - 1 > Nmax && cheb_error("MATLAB:bvp4c:SingJac",
                "Unable to solve the collocation equations -- a singular Jacobian encountered.")
            Fc = reduce(hcat, [P.f(x[i], Y[:, i], p) for i in eachindex(x)])
            xn = sort!(vcat(x, (x[1:end-1] .+ x[2:end]) ./ 2); rev = x[end] < x[1])
            Y = reduce(hcat, [_bvp_interp3(x, Y, Fc, xx) for xx in xn])
            x = xn
            continue
        end
        res, F = _bvp4c_residual(P, x, Y, p)
        maxres = maximum(res)
        maxres < rtol && break
        xn = _bvp_newmesh(x, res, rtol, 3.5)
        if length(xn) > Nmax
            cheb_warn("MATLAB:bvp4c:RelTolNotMet",
                "Unable to meet the tolerance without using more than $Nmax mesh points. " *
                "The last mesh of $(length(x)) points and the solution are available in " *
                "the output argument. The maximum residual is $maxres, while requested " *
                "accuracy is $rtol.")
            break
        end
        Y = reduce(hcat, [_bvp_interp3(x, Y, F, xx) for xx in xn])
        x = xn
    end
    F = reduce(hcat, [P.f(x[i], Y[:, i], p) for i in eachindex(x)])
    if showstats
        println("The solution was obtained on a mesh of $(length(x)) points.")
        println("The maximum residual is $(maxres).")
        println("There were $(P.nODE) calls to the ODE function.")
        println("There were $(P.nBC) calls to the BC function.")
    end
    sol = MStruct()
    sol.solver = "bvp4c"
    sol.x = reshape(x, 1, :)
    sol.y = Y
    sol.yp = F
    if P.npar > 0
        sol.parameters = p
    end
    sol.stats = MStruct(nmeshpoints = length(x), maxres = maxres,
                        nODEevals = P.nODE, nBCevals = P.nBC)
    return sol
end

function _bvp_interp3(x, Y, F, xx)
    tdir = sign(x[end] - x[1])
    i = xx == x[end] ? length(x) - 1 : _deval_find(x, xx, tdir)
    xx == x[i] && return Y[:, i]
    xx == x[i+1] && return Y[:, i+1]
    return _bvp_hermite3(xx, x[i], Y[:, i], x[i+1], Y[:, i+1], F[:, i], F[:, i+1])[1]
end

"""
    sol = bvp5c(odefun, bcfun, solinit, options = nothing)

MATLAB-compatible BVP solver based on 4-stage Lobatto IIIA collocation
(a C1 quartic, 5th order uniformly) with control of an estimate of the true
error (Kierzenka & Shampine 2008).  Same interface as [`bvp4c`](@ref); the
solution has fields `solver = "bvp5c"`, `x`, `y`, `idata` (`yp`, `ymid`),
`stats` (`nmeshpoints, maxerr, nODEevals, nBCevals`) and `parameters`.
"""
Base.@nospecializeinfer function bvp5c(@nospecialize(odefun), @nospecialize(bcfun), solinit, options = nothing)
    x, Y, p, P, rtol, Nmax, showstats = _bvp_setup("bvp5c", odefun, bcfun, solinit, options)
    n = P.n
    c = _LOB4_C
    # initial internal stages from the cubic interpolant of the guess
    F = reduce(hcat, [P.f(x[i], Y[:, i], p) for i in eachindex(x)])
    stages(x, Y, F) = (reduce(hcat, [_bvp_hermite3(x[i] + c[2] * (x[i+1] - x[i]), x[i], Y[:, i], x[i+1], Y[:, i+1], F[:, i], F[:, i+1])[1] for i in 1:length(x)-1]),
                       reduce(hcat, [_bvp_hermite3(x[i] + c[3] * (x[i+1] - x[i]), x[i], Y[:, i], x[i+1], Y[:, i+1], F[:, i], F[:, i+1])[1] for i in 1:length(x)-1]))
    S2, S3 = stages(x, Y, F)
    maxerr = Inf
    YP = F
    Ymid = zeros(n, length(x) - 1)
    for iter in 1:100
        Y, S2, S3, p, ok = _bvp5c_solve(P, x, Y, S2, S3, p)
        if !ok
            length(x) * 2 - 1 > Nmax && cheb_error("MATLAB:bvp5c:SingJac",
                "Unable to solve the collocation equations -- a singular Jacobian encountered.")
            Fc = reduce(hcat, [P.f(x[i], Y[:, i], p) for i in eachindex(x)])
            xn = sort!(vcat(x, (x[1:end-1] .+ x[2:end]) ./ 2); rev = x[end] < x[1])
            Y = reduce(hcat, [_bvp_interp3(x, Y, Fc, xx) for xx in xn])
            x = xn
            F = reduce(hcat, [P.f(x[i], Y[:, i], p) for i in eachindex(x)])
            S2, S3 = stages(x, Y, F)
            continue
        end
        YP, Ymid = _bvp5c_interp_data(P, x, Y, S2, S3, p)
        err = _bvp5c_errest(P, x, Y, YP, Ymid, p)
        maxerr = maximum(err)
        maxerr < rtol && break
        xn = _bvp_newmesh(x, err, rtol, 5.0)
        if length(xn) > Nmax
            cheb_warn("MATLAB:bvp5c:RelTolNotMet",
                "Unable to meet the tolerance without using more than $Nmax mesh points. " *
                "The maximum error is $maxerr, while requested accuracy is $rtol.")
            break
        end
        # interpolate the current quartics onto the new mesh
        tdir = sign(x[end] - x[1])
        ev(xx) = begin
            i = xx == x[end] ? length(x) - 1 : _deval_find(x, xx, tdir)
            _bvp_hermite4(xx, x[i], Y[:, i], x[i+1], Y[:, i+1], YP[:, i], YP[:, i+1], Ymid[:, i])[1]
        end
        Yn = reduce(hcat, [ev(xx) for xx in xn])
        S2 = reduce(hcat, [ev(xn[i] + c[2] * (xn[i+1] - xn[i])) for i in 1:length(xn)-1])
        S3 = reduce(hcat, [ev(xn[i] + c[3] * (xn[i+1] - xn[i])) for i in 1:length(xn)-1])
        x = xn
        Y = Yn
    end
    if showstats
        println("The solution was obtained on a mesh of $(length(x)) points.")
        println("The maximum error is $(maxerr).")
        println("There were $(P.nODE) calls to the ODE function.")
        println("There were $(P.nBC) calls to the BC function.")
    end
    sol = MStruct()
    sol.solver = "bvp5c"
    sol.x = reshape(x, 1, :)
    sol.y = Y
    sol.idata = MStruct(yp = YP, ymid = Ymid)
    if P.npar > 0
        sol.parameters = p
    end
    sol.stats = MStruct(nmeshpoints = length(x), maxerr = maxerr,
                        nODEevals = P.nODE, nBCevals = P.nBC)
    return sol
end

# Finite-difference Jacobians (Salane's adaptive increments, as described in
# Shampine & Reichelt, "The MATLAB ODE Suite", Sec. 4), and helpers shared by
# the implicit solvers (Jacobian options, mass matrices, consistent initial
# conditions of DAEs).

"""
    dFdy, fac, nfevals = numjac(F, t, y, Fty, thresh, fac = nothing, vectorized = false)

Approximate the Jacobian `dF/dy` of `F(t, y)` at `(t, y)` (with `Fty = F(t, y)`)
by forward differences with increments adapted from call to call through
`fac` (MATLAB `numjac`).  `thresh` is the threshold of significance for `y`
(scalar or vector).  With `vectorized = true`, `F(t, Y)` is called once with a
matrix `Y` whose columns are the perturbed states.
"""
function numjac(F, t, y::AbstractVector, Fty::AbstractVector, thresh, fac = nothing,
                vectorized::Bool = false)
    epsm = eps()
    br = epsm^0.875
    bl = epsm^0.75
    bu = epsm^0.25
    facmin = epsm^0.78
    facmax = 0.1
    ny = length(y)
    nF = length(Fty)
    T = promote_type(eltype(y), eltype(Fty))
    thr = thresh isa Number ? fill(Float64(thresh), ny) :
          (length(thresh) == 1 ? fill(Float64(thresh[1]), ny) : Vector{Float64}(vec(thresh)))
    fac = (fac === nothing || isempty(fac)) ? fill(sqrt(epsm), ny) : copy(fac)
    yscale = [max(abs(y[i]), thr[i]) for i in 1:ny]
    del = [(y[i] + fac[i] * yscale[i]) - y[i] for i in 1:ny]
    for j in 1:ny
        del[j] == 0 || continue
        while true
            if fac[j] < facmax
                fac[j] = min(100 * fac[j], facmax)
                del[j] = (y[j] + fac[j] * yscale[j]) - y[j]
                del[j] != 0 && break
            else
                del[j] = thr[j]
                break
            end
        end
    end
    if nF == ny
        for i in 1:ny
            del[i] = (real(Fty[i]) >= 0 ? 1 : -1) * abs(del[i])
        end
    end
    nfe = 0
    Fdel = zeros(T, nF, ny)
    if vectorized
        Ydel = repeat(Vector{T}(y), 1, ny)
        for j in 1:ny
            Ydel[j, j] += del[j]
        end
        Fdel .= F(t, Ydel)
        nfe = 1
    else
        ydel = Vector{T}(y)
        for j in 1:ny
            ydel[j] = y[j] + del[j]
            Fdel[:, j] = F(t, ydel)
            ydel[j] = y[j]
        end
        nfe = ny
    end
    Fdiff = Fdel .- Fty
    dFdy = Fdiff ./ transpose(del)
    Difmax = zeros(ny)
    Rowmax = ones(Int, ny)
    for j in 1:ny
        m = -1.0
        for i in 1:nF
            v = abs(Fdiff[i, j])
            if v > m
                m = v
                Rowmax[j] = i
            end
        end
        Difmax[j] = max(m, 0.0)
    end
    absFty = abs.(Fty)
    absFdelRm = [abs(Fdel[Rowmax[j], j]) for j in 1:ny]
    absFtyRm = [absFty[Rowmax[j]] for j in 1:ny]
    jsel = [((absFdelRm[j] != 0) && (absFtyRm[j] != 0)) || (Difmax[j] == 0) for j in 1:ny]
    if any(jsel)
        ydel = Vector{T}(y)
        Fscale = max.(absFdelRm, absFtyRm)
        k1 = Difmax .<= br .* Fscale
        for k in 1:ny
            (jsel[k] && k1[k]) || continue
            tmpfac = min(sqrt(fac[k]), facmax)
            dl = (y[k] + tmpfac * yscale[k]) - y[k]
            if tmpfac != fac[k] && dl != 0
                if nF == ny
                    dl = real(Fty[k]) >= 0 ? abs(dl) : -abs(dl)
                end
                ydel[k] = y[k] + dl
                fdel = vectorized ? vec(F(t, reshape(ydel, :, 1))) : F(t, ydel)
                nfe += 1
                ydel[k] = y[k]
                fdiff = fdel .- Fty
                tmp = fdiff ./ dl
                difmax, rowmax = findmax(abs.(fdiff))
                if tmpfac * norm(tmp, Inf) >= norm(view(dFdy, :, k), Inf)
                    dFdy[:, k] = tmp
                    fscale = max(abs(fdel[rowmax]), absFty[rowmax])
                    if difmax <= bl * fscale
                        fac[k] = min(10 * tmpfac, facmax)
                    elseif difmax > bu * fscale
                        fac[k] = max(0.1 * tmpfac, facmin)
                    else
                        fac[k] = tmpfac
                    end
                end
            end
        end
        for k in 1:ny
            if jsel[k] && !k1[k] && Difmax[k] <= bl * Fscale[k]
                fac[k] = min(10 * fac[k], facmax)
            end
        end
        for k in 1:ny
            if jsel[k] && Difmax[k] > bu * Fscale[k]
                fac[k] = max(0.1 * fac[k], facmin)
            end
        end
    end
    return dFdy, fac, nfe
end

# ------------------------------------------------------------ Jacobian setup --

mutable struct _ODEJac
    analytic::Any          # nothing, constant matrix, or function J(t, y)
    constant::Bool
    fac::Union{Nothing,Vector{Float64}}
    thresh::Vector{Float64}
    vectorized::Bool
    pattern::Any
end

function _ode_jac_init(a)
    J = odeget(a.options, "Jacobian", nothing)
    vect = _ode_onoff(odeget(a.options, "Vectorized", "off"))
    pat = odeget(a.options, "JPattern", nothing)
    thr = length(a.atol) == 1 ? fill(a.atol[1], a.neq) : copy(a.atol)
    constant = J !== nothing && !(J isa Function)
    jc = odeget(a.options, "JConstant", nothing)
    jc !== nothing && _ode_onoff(jc) && (constant = true)
    return _ODEJac(J, constant, nothing, thr, vect, pat)
end

# Evaluate the Jacobian at (t, y); fty = f(t, y) (needed for numjac).
# `fraw` is the raw (counted) rhs.  Returns (dfdy, extra nfevals counted
# outside fraw).
function _ode_jac_eval(jac::_ODEJac, a, fraw, t, y, fty)
    if jac.analytic !== nothing
        J = jac.analytic isa Function ? jac.analytic(t, y, a.extras...) : jac.analytic
        J isa Number && (J = fill(J, 1, 1))
        return Matrix{promote_type(eltype(J), a.T)}(J)
    end
    if jac.vectorized
        Fv = (tt, Y) -> begin
            a.nfe[] += 1
            R = a.raw(tt, Y)
            reshape(R, size(Y, 1), :)
        end
        dfdy, jac.fac, _ = numjac(Fv, t, y, fty, jac.thresh, jac.fac, true)
    else
        dfdy, jac.fac, _ = numjac(fraw, t, y, fty, jac.thresh, jac.fac, false)
    end
    return dfdy
end

# ----------------------------------------------------------- mass matrices --

# Mass matrix at (t, y) for the implicit solvers.
function _ode_mass(a, t, y)
    a.Mtype == 0 && return nothing
    a.Mtype == 1 && return _ode_fullmat(a.Mfun)
    a.Mtype == 2 && return _ode_fullmat(a.Mfun(t))
    return _ode_fullmat(a.Mfun(t, y))
end
_ode_fullmat(M::Number) = fill(M isa Complex ? ComplexF64(M) : Float64(M), 1, 1)
_ode_fullmat(M::AbstractMatrix) = M

# Is the problem a DAE (singular mass matrix)?
function _ode_isdae(a, M)
    a.Mtype == 0 && return false
    ms = lowercase(String(odeget(a.options, "MassSingular", "maybe")))
    ms == "no" && return false
    ms == "yes" && return true
    # 'maybe': test the (initial) mass matrix
    Mf = Matrix(M)
    return rank(Mf) < size(Mf, 1)
end

"""
Consistent initial conditions for an index-1 DAE `M y' = f(t, y)` with a
singular (state-independent) mass matrix (cf. Shampine, Reichelt &
Kierzenka, "Solving index-1 DAEs in MATLAB and Simulink", SIAM Rev. 1999).
The algebraic equations / variables are identified from a rank-revealing QR
factorization of M; the algebraic variables are corrected by simplified
Newton iterations until the algebraic equations hold to within the
tolerances.  Returns `(y0, yp0)`.
"""
function _ode_daeic(a, fcn, t0, y0, f0, M, dfdy, rtol)
    neq = length(y0)
    Mf = Matrix(M)
    F = qr(Mf, ColumnNorm())
    R = F.R
    tolr = max(size(Mf)...) * eps(max(abs(R[1, 1]), 1.0))
    r = count(i -> abs(R[i, i]) > tolr, 1:min(size(R)...))
    Q = Matrix(F.Q)
    # algebraic equations: last neq-r rows of Q' * (M y' - f) = - Q2' f
    Q2 = Q[:, r+1:end]
    # null space of M: the algebraic directions
    Nf = nullspace(Mf)
    y = copy(y0)
    f = copy(f0)
    thr = length(a.threshold) == 1 ? fill(a.threshold[1], neq) : a.threshold
    G = transpose(Q2) * Matrix(dfdy) * Nf        # dg/dz for y = y + Nf*z
    (size(G, 1) == size(G, 2)) || cheb_error("MATLAB:daeic12:IndexGTOne",
        "This DAE appears to be of index greater than 1.")
    Gf = lu(G; check = false)
    issuccess(Gf) || cheb_error("MATLAB:daeic12:IndexGTOne",
        "This DAE appears to be of index greater than 1.")
    # simplified Newton iteration on the algebraic equations
    for iter in 1:10
        g = transpose(Q2) * f
        wt = [max(abs(y[i]), thr[i]) for i in 1:neq]
        dy = Nf * (-(Gf \ g))
        norm(dy ./ wt, Inf) <= 1e-3 * rtol && break
        y = y + dy
        f = fcn(t0, y)
        iter == 10 && cheb_error("MATLAB:daeic12:ConvergenceFailure",
            "Need a better guess y0 for consistent initial conditions.")
    end
    # consistent slope: M yp = f on the differential part; the algebraic
    # part follows from differentiating the constraints (f_t neglected).
    yp = pinv(Mf) * f
    if size(G, 1) > 0
        yp = yp + Nf * (-(Gf \ (transpose(Q2) * (dfdy * yp))))
    end
    return y, yp, f
end

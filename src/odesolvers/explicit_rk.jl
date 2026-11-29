# Explicit Runge-Kutta solvers: ode45 (Dormand-Prince 5(4)), ode23
# (Bogacki-Shampine 3(2)).  The driver also supports non-FSAL pairs with extra
# stages for the continuous extension (`nextra`, `BI`), as needed for MATLAB's
# ode78/ode89 (Verner's 8(7) and 9(8) pairs); those are not provided yet
# because the coefficient tables could not be obtained in this port.
#
# MATLAB facts used (black-box measurements): ode78/ode89 use pow = 1/8, 1/9
# in the initial step formula, Refine = 8, and cost 12/15 f-evaluations per
# failed step and 17/21 per successful step.
#
# Step-size control follows Shampine & Reichelt, "The MATLAB ODE Suite",
# SIAM J. Sci. Comput. 18 (1997): local extrapolation, error per step
# measured in a weighted max norm (or 2-norm with NormControl), initial step
# from the size of y'(t0), step changes limited by factors of 5 (increase)
# and 0.1 / 0.5 (decrease after a failure).

struct _RKMethod
    name::String
    s::Int                  # stages of a step (FSAL methods: incl. last stage)
    c::Vector{Float64}      # nodes (length s + nextra)
    A::Matrix{Float64}      # coefficients (s + nextra) x (s + nextra)
    b::Vector{Float64}      # weights of the propagated solution (length s)
    E::Vector{Float64}      # error weights (length s): err = h * F * E
    fsal::Bool
    pow::Float64            # 1 / (order of the error estimate + 1)
    refine::Int             # default Refine
    failfac::Float64        # minimum step reduction after a first failure
    nextra::Int             # extra stages for the continuous extension
    BI::Matrix{Float64}     # y(t+sh) = y + h * F * BI * [s, s^2, ..., s^p]
end

# ----------------------------------------------------------------- tableaus --

function _rk_dp5()
    c = [0, 1/5, 3/10, 4/5, 8/9, 1, 1]
    A = zeros(7, 7)
    A[2, 1] = 1/5
    A[3, 1:2] = [3/40, 9/40]
    A[4, 1:3] = [44/45, -56/15, 32/9]
    A[5, 1:4] = [19372/6561, -25360/2187, 64448/6561, -212/729]
    A[6, 1:5] = [9017/3168, -355/33, 46732/5247, 49/176, -5103/18656]
    A[7, 1:6] = [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84]
    b = [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0]
    E = [71/57600, 0, -71/16695, 71/1920, -17253/339200, 22/525, -1/40]
    BI = [1 -183/64 37/12 -145/128
          0 0 0 0
          0 1500/371 -1000/159 1000/371
          0 -125/32 125/12 -375/64
          0 9477/3392 -729/106 25515/6784
          0 -11/7 11/3 -55/28
          0 3/2 -4 5/2]
    return _RKMethod("ode45", 7, c, A, b, E, true, 1/5, 4, 0.1, 0, BI)
end

function _rk_bs3()
    c = [0, 1/2, 3/4, 1]
    A = zeros(4, 4)
    A[2, 1] = 1/2
    A[3, 1:2] = [0, 3/4]
    A[4, 1:3] = [2/9, 1/3, 4/9]
    b = [2/9, 1/3, 4/9, 0]
    E = [-5/72, 1/12, 1/9, -1/8]
    BI = [1 -4/3 5/9
          0 1 -2/3
          0 4/3 -8/9
          0 -1 1]
    return _RKMethod("ode23", 4, c, A, b, E, true, 1/3, 1, 0.5, 0, BI)
end

const _RK_DP5 = _rk_dp5()
const _RK_BS3 = _rk_bs3()

# ------------------------------------------------------------ interpolation --

# Continuous extension: y(tt) for tt in the step [t, t+h] with stages F.
function _rk_ntrp(m::_RKMethod, tt::Real, t::Real, y::AbstractVector, h::Real,
                  F::AbstractMatrix, idxNN::Vector{Int} = Int[])
    s = (tt - t) / h
    p = size(m.BI, 2)
    w = zeros(size(m.BI, 1))
    sk = 1.0
    for k in 1:p
        sk *= s
        for j in axes(m.BI, 1)
            w[j] += (h * m.BI[j, k]) * sk
        end
    end
    yi = y + _rk_comb!(similar(y, promote_type(eltype(F), Float64)), F, w, length(w))
    isempty(idxNN) || (yi[idxNN] = max.(real.(yi[idxNN]), 0))
    return yi
end

# Derivative of the continuous extension.
function _rk_ntrp_deriv(m::_RKMethod, tt::Real, t::Real, h::Real, F::AbstractMatrix)
    s = (tt - t) / h
    p = size(m.BI, 2)
    w = zeros(size(m.BI, 1))
    sk = 1.0
    for k in 1:p
        for j in axes(m.BI, 1)
            w[j] += m.BI[j, k] * k * sk
        end
        sk *= s
    end
    return F * w
end

# ------------------------------------------------------------------- driver --

# out = F[:, 1:n] * c  (summed column by column, as a matrix-vector product)
function _rk_comb!(out::AbstractVector, F::AbstractMatrix, c::AbstractVector, n::Int)
    fill!(out, 0)
    @inbounds for k in 1:n
        ck = c[k]
        for i in eachindex(out)
            out[i] += F[i, k] * ck
        end
    end
    return out
end

function _ode_explicit_rk(m::_RKMethod, odefun, tspan, y0, options, extras, nargout::Int)
    a = _ode_arguments(m.name, odefun, tspan, y0, options, extras)
    T = a.T
    fcn = a.fcn
    neq = a.neq
    t0, tfinal, tdir = a.t0, a.tfinal, a.tdir
    rtol, threshold, normcontrol = a.rtol, a.threshold, a.normcontrol
    hmax = a.hmax
    pow = m.pow
    idxNN = _ode_nonnegative(a, a.options)
    nonNegative = !isempty(idxNN)
    thrNN = nonNegative ? (length(threshold) == 1 ? fill(threshold[1], length(idxNN)) :
                           threshold[idxNN]) : Float64[]

    ev = _ode_events_init(a, T)
    out = _ode_output_init(a, nargout, m.refine)

    nst = m.s + m.nextra
    t = t0
    y = copy(a.y0)
    f0 = a.f0
    if nonNegative
        f0 = copy(f0)
        for i in idxNN
            (real(y[i]) <= 0) && (f0[i] = max(real(f0[i]), 0))
        end
        fcnNN = fcn
        fcn = (tt, yy) -> begin
            fy = fcnNN(tt, yy)
            for i in idxNN
                (real(yy[i]) <= 0) && (fy[i] = max(real(fy[i]), 0))
            end
            fy
        end
    end
    normy = a.normy

    # Initial step size
    htspan = abs(tfinal - t0)
    hmin = 16 * eps(t)
    if a.htry === nothing
        absh = min(hmax, htspan)
        if normcontrol
            rh = (norm(f0) / max(normy, threshold[1])) / (0.8 * rtol^pow)
        else
            rh = _ode_infnormw(f0, _ode_maxabsthr(y, threshold)) / (0.8 * rtol^pow)
        end
        if absh * rh > 1
            absh = 1 / rh
        end
        absh = max(absh, hmin)
    else
        absh = min(hmax, max(hmin, a.htry))
    end

    F = zeros(T, neq, nst)
    F[:, 1] = f0
    nsteps = 0
    nfailed = 0
    f3d = Matrix{T}[]          # stages of each step (for deval)
    hstep = Float64[]           # step used for the stages
    ytmp = similar(y)
    inc = similar(y)
    hA = zeros(nst)
    done = false
    ynew = y
    tnew = t
    err = 0.0
    lastcol = m.fsal ? m.s : 0

    while !done
        hmin = 16 * eps(t)
        absh = min(hmax, max(hmin, absh))
        h = tdir * absh
        if 1.1 * absh >= abs(tfinal - t)
            h = tfinal - t
            absh = abs(h)
            done = true
        end
        nofailed = true
        while true
            # stages 2 .. (s-1 for FSAL, s otherwise)
            nlast = m.fsal ? m.s - 1 : m.s
            for j in 2:nlast
                for k in 1:j-1
                    hA[k] = h * m.A[j, k]
                end
                _rk_comb!(inc, F, hA, j - 1)
                ytmp .= y .+ inc
                F[:, j] = fcn(t + h * m.c[j], ytmp)
            end
            tnew = t + h
            if done
                tnew = tfinal
            end
            hused = h
            h = tnew - t           # purify h
            for k in 1:nlast
                hA[k] = hused * m.b[k]
            end
            _rk_comb!(inc, F, hA, nlast)
            ynew = y .+ inc
            if m.fsal
                F[:, m.s] = fcn(tnew, ynew)
            end
            # error estimate
            fE = zeros(T, neq)
            _rk_comb!(fE, F, m.E, m.s)
            NNreject = false
            if normcontrol
                normynew = norm(ynew)
                errwt = max(max(normy, normynew), threshold[1])
                err = absh * (norm(fE) / errwt)
                if nonNegative && err <= rtol && any(i -> real(ynew[i]) < 0, idxNN)
                    errNN = norm(max.(0, -real.(ynew[idxNN]))) / errwt
                    if errNN > rtol
                        err = errNN
                        NNreject = true
                    end
                end
            else
                err = absh * _ode_infnormw(fE, _ode_errwt(y, ynew, threshold))
                if nonNegative && err <= rtol && any(i -> real(ynew[i]) < 0, idxNN)
                    errNN = _ode_infnormw(max.(0, -real.(ynew[idxNN])), thrNN)
                    if errNN > rtol
                        err = errNN
                        NNreject = true
                    end
                end
            end
            if err > rtol
                nfailed += 1
                if absh <= hmin
                    cheb_warn("MATLAB:$(m.name):IntegrationTolNotMet",
                        "Failure at t=$(t).  Unable to meet integration tolerances " *
                        "without reducing the step size below the smallest value " *
                        "allowed ($(hmin)) at time t.")
                    stats = MStruct(nsteps = nsteps, nfailed = nfailed, nfevals = a.nfe[])
                    idata = _rk_idata(m, f3d, hstep, idxNN, neq, T)
                    return _ode_finish(a, out, ev, stats, idata, nargout)
                end
                if nofailed
                    nofailed = false
                    if NNreject
                        absh = max(hmin, 0.5 * absh)
                    else
                        absh = max(hmin, absh * max(m.failfac, 0.8 * (rtol / err)^pow))
                    end
                else
                    absh = max(hmin, 0.5 * absh)
                end
                h = tdir * absh
                done = false
            else
                break
            end
        end
        nsteps += 1

        # extra stages of the continuous extension
        if !m.fsal
            F[:, m.s+1] = fcn(tnew, ynew)
        end
        for j in (m.s + (m.fsal ? 1 : 2)):nst
            for k in 1:j-1
                hA[k] = h * m.A[j, k]
            end
            _rk_comb!(inc, F, hA, j - 1)
            ytmp .= y .+ inc
            F[:, j] = fcn(t + h * m.c[j], ytmp)
        end
        nonNegative && (ynew[idxNN] = max.(real.(ynew[idxNN]), 0))

        Fstep = copy(F)
        hstp = h
        tstep = t
        ystep = y
        ntrp = tt -> _rk_ntrp(m, tt, tstep, ystep, hstp, Fstep, idxNN)

        stop = false
        if ev !== nothing
            te, ye, ie, vnew, stop = _ode_zero(ntrp, ev, t, y, tnew, ynew, t0)
            append!(ev.te, te); append!(ev.ye, ye); append!(ev.ie, ie)
            ev.v = vnew
            if stop
                tnew = te[end]
                ynew = ye[end]
                done = true
            end
        end
        push!(f3d, Fstep)
        push!(hstep, hstp)
        # (for a step truncated by a terminal event, the refined output points
        # lie in [t, te] and use the interpolant of the full step)
        outstop = _ode_output_step!(out, ntrp, t, tnew, ynew, stop)
        outstop && (done = true)
        done && break

        if nofailed
            temp = 1.25 * (err / rtol)^pow
            if temp > 0.2
                absh = absh / temp
            else
                absh = 5.0 * absh
            end
        end
        t = tnew
        y = ynew
        if normcontrol
            normy = norm(ynew)
        end
        if m.fsal
            F[:, 1] = F[:, m.s]
        else
            F[:, 1] = F[:, m.s+1]
        end
    end
    stats = MStruct(nsteps = nsteps, nfailed = nfailed, nfevals = a.nfe[], tfinal = tfinal)
    idata = _rk_idata(m, f3d, hstep, idxNN, neq, T)
    return _ode_finish(a, out, ev, stats, idata, nargout)
end

function _rk_idata(m::_RKMethod, f3d, hstep, idxNN, neq, T)
    nst = m.s + m.nextra
    F3 = zeros(T, neq, nst, length(f3d))
    for k in eachindex(f3d)
        F3[:, :, k] = f3d[k]
    end
    return MStruct(f3d = F3, h = copy(hstep), idxNonNegative = idxNN)
end

# ----------------------------------------------------------------- solvers --

"""
    sol = ode45(odefun, tspan, y0, opts = nothing)
    t, y = ode45(odefun, tspan, y0, opts; nargout = 2)
    t, y, te, ye, ie = ode45(odefun, tspan, y0, opts; nargout = 5)

MATLAB-compatible explicit Runge-Kutta (Dormand-Prince 5(4)) solver of
`y' = odefun(t, y)` (or `M y' = f` with a nonsingular `Mass`).

* `odefun(t, y)` gets `y::Vector` and returns a vector (scalar for one
  equation).  Extra trailing arguments `ode45(f, tspan, y0, opts, p1, p2)`
  are passed on as `odefun(t, y, p1, p2)`.
* `tspan = [t0, tfinal]` or a monotone vector of output times.
* `opts` from [`odeset`](@ref): RelTol (1e-3), AbsTol (1e-6, scalar or
  vector), NormControl, InitialStep, MaxStep (0.1|tfinal-t0|), Events,
  Mass, MStateDependence, NonNegative, OutputFcn, OutputSel, Refine (4),
  Stats.

`nargout = 1` returns a solution structure (`MStruct` with `solver, extdata,
x, y, stats, idata` and `xe, ye, ie` with events; `x` is a 1 x N Matrix,
`y` neq x N) to be evaluated with [`deval`](@ref).  `nargout = 2` returns
`t` (Vector) and `y` (N x neq Matrix) at the steps (refined, Refine = 4) or
at the points of `tspan` if `length(tspan) > 2`; `nargout = 5` also returns
the events `te` (Vector), `ye` (ne x neq), `ie` (Vector{Int}).
"""
ode45(odefun, tspan, y0, options = nothing, extras...; nargout::Int = 1) =
    _ode_explicit_rk(_RK_DP5, odefun, tspan, y0, options, extras, nargout)

"""
    ode23(odefun, tspan, y0, opts = nothing; nargout = 1)

MATLAB-compatible Bogacki-Shampine 3(2) solver.  Same interface as
[`ode45`](@ref) (default Refine = 1).
"""
ode23(odefun, tspan, y0, options = nothing, extras...; nargout::Int = 1) =
    _ode_explicit_rk(_RK_BS3, odefun, tspan, y0, options, extras, nargout)

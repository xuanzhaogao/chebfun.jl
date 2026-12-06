# Explicit Runge-Kutta solvers: ode45 (Dormand-Prince 5(4)), ode23
# (Bogacki-Shampine 3(2)), ode78 and ode89 (Verner 8(7) and 9(8)).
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

# Continuous extension: y(tt) and optionally y'(tt) on [t, t+h] with stages F.
function _rk_ntrp(m::_RKMethod, tt::Real, t::Real, y::AbstractVector, h::Real,
                  F::AbstractMatrix, idxNN::Vector{Int}, wantyp::Bool = false)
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
    yp = wantyp ? _rk_ntrp_deriv(m, tt, t, h, F) : yi
    for j in idxNN
        v = real(yi[j])
        yi[j] = max(v, 0)
        if wantyp && v < 0
            yp[j] = 0
        end
    end
    return yi, yp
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

# out = F[:, 1:n] * (scale * c[1:n]), summed column by column.
function _rk_comb!(out::AbstractVector, F::AbstractMatrix, c::AbstractVector, n::Int,
                   scale::Real = 1.0)
    fill!(out, 0)
    @inbounds for k in 1:n
        ck = scale * c[k]
        for i in eachindex(out)
            out[i] += F[i, k] * ck
        end
    end
    return out
end

mutable struct _RKWorkspace
    F::Union{Matrix{Float64},Matrix{ComplexF64}}
    inc::Union{Vector{Float64},Vector{ComplexF64}}
    ytmp::Union{Vector{Float64},Vector{ComplexF64}}
end

function _rk_store_stage!(work::_RKWorkspace, j, fy)
    F = work.F
    if eltype(F) === Float64 && eltype(fy) <: Complex
        # Keep earlier evaluations of the current step when its type widens.
        F = work.F = Matrix{ComplexF64}(F)
        work.inc = similar(work.inc, ComplexF64)
        work.ytmp = similar(work.ytmp, ComplexF64)
    end
    F[:, j] = fy
    return nothing
end

Base.@nospecializeinfer function _ode_explicit_rk(
    m::_RKMethod, @nospecialize(odefun), tspan, y0, options, extras, nargout::Int)
    a = _ode_arguments(m.name, odefun, tspan, y0, options, extras; promote_rhs = true)
    idxNN = _ode_nonnegative(a, a.options; allow_normcontrol = m.name in ("ode78", "ode89"))
    # Solving with a mass matrix can promote the initial derivative and the
    # automatic step size. Leave the controller free to widen in that case.
    S = a.f0 isa Union{Vector{Float64},Vector{ComplexF64}} ? Float64 : Any
    isempty(idxNN) && return _ode_rk_integrate(m, a, a.fcn, a.f0, idxNN, nargout, S)

    f0 = copy(a.f0)
    for i in idxNN
        (real(a.y0[i]) <= 0) && (f0[i] = max(real(f0[i]), 0))
    end
    fcn = _ode_rk_nonnegative(a.fcn, idxNN)
    return _ode_rk_integrate(m, a, fcn, f0, idxNN, nargout, S)
end

function _ode_rk_nonnegative(rhs, idxNN)
    return (t, y) -> begin
        fy = rhs(t, y)
        for i in idxNN
            (real(y[i]) <= 0) && (fy[i] = max(real(fy[i]), 0))
        end
        fy
    end
end

# Specialize on the normalized state and RHS wrapper, which erases the
# user callback's type.
function _ode_rk_integrate(m::_RKMethod, a, fcn::F, f0, idxNN, nargout::Int, ::Type{S}) where {F,S}
    T0 = _ode_eltype(a.y0, f0)
    neq = a.neq
    t0, tfinal, tdir = a.t0, a.tfinal, a.tdir
    rtol, threshold, normcontrol = a.rtol, a.threshold, a.normcontrol
    hmax = a.hmax
    pow = m.pow
    step_power = m.fsal ? (^) : mpower
    nonNegative = !isempty(idxNN)
    thrNN = nonNegative ? (length(threshold) == 1 ? fill(threshold[1], length(idxNN)) :
                           threshold[idxNN]) : Float64[]

    # Previously recorded values can remain real until the outputs are assembled.
    V = Union{Vector{Float64},Vector{ComplexF64}}
    # Verner trial states can widen with the step size after a mass matrix solve.
    Y = S === Float64 ? V : Any
    ev = _ode_events_init(a, T0; V = V)
    out = _ode_output_init(a, nargout, m.refine, V)

    nst = m.s + m.nextra
    local t::S = t0
    local y::V = Vector{T0}(a.y0)
    local normy::S = a.normy
    local absh::S

    # Initial step size
    if a.htry === nothing
        # The first output interval sets the scale for the automatic step.
        absh = min(hmax, abs(a.tspan[2] - t0))
        safety = 0.8 * (step_power(rtol, pow)::Float64)
        if normcontrol
            rh = (norm(f0) / max(normy, threshold[1])) / safety
        else
            rh = _ode_infnormw(f0, _ode_maxabsthr(y, threshold)) / safety
        end
        if absh * rh > 1
            absh = 1 / rh
        end
    else
        absh = a.htry
    end

    work = _RKWorkspace(zeros(T0, neq, nst), similar(y), similar(y))
    _rk_store_stage!(work, 1, f0)
    nsteps = 0
    nfailed = 0
    f3d = Union{Matrix{Float64},Matrix{ComplexF64}}[]  # stages of each step (for deval)
    hstep = Float64[]           # step used for the stages
    done = false
    local ynew::Y = y
    local tnew::S = t
    local err::S = 0.0

    while !done
        hmin = 16 * eps(t)
        # MaxStep can be smaller than the spacing between floating-point times.
        absh = max(hmin, min(hmax, absh))
        h = tdir * absh
        if 1.1 * absh >= abs(tfinal - t)
            h = tfinal - t
            absh = abs(h)
            done = true
        end
        nofailed = true
        while true
            tnew = done ? tfinal : t + h
            tnew == t && cheb_error("MATLAB:$(m.name):IntegrationTolNotMet",
                "Step size is too small to advance from t=$(t).")
            # stages 2 .. (s-1 for FSAL, s otherwise)
            nlast = m.fsal ? m.s - 1 : m.s
            # R2025a's Verner stages apply h after summing the increments.
            coeff_scale, state_scale = m.fsal ? (h, 1.0) : (1.0, h)
            for j in 2:nlast
                _rk_comb!(work.inc, work.F, view(m.A, j, :), j - 1, coeff_scale)
                work.ytmp .= y .+ state_scale .* work.inc
                _rk_store_stage!(work, j, fcn(t + h * m.c[j], work.ytmp))
            end
            h = tnew - t           # purify h
            _rk_comb!(work.inc, work.F, m.b, nlast, coeff_scale)
            ynew = y .+ state_scale .* work.inc
            if m.fsal
                _rk_store_stage!(work, m.s, fcn(tnew, ynew))
            end
            # error estimate
            fE = similar(work.inc)
            _rk_comb!(fE, work.F, m.E, m.s)
            # The Verner methods scale retries by the state at the step start.
            start_scale = !m.fsal && !nofailed
            NNreject = false
            if normcontrol
                ynorm = start_scale ? normy : max(normy, norm(ynew))
                errwt = max(ynorm, threshold[1])
                err = absh * (norm(fE) / errwt)
                if nonNegative && err <= rtol && _rk_anynegative(ynew, idxNN)
                    errNN = norm(max.(0, -real.(ynew[idxNN]))) / errwt
                    if errNN > rtol
                        err = errNN
                        NNreject = true
                    end
                end
            else
                errwt = start_scale ? _ode_maxabsthr(y, threshold) : _ode_errwt(y, ynew, threshold)
                err = absh * _ode_infnormw(fE, errwt)
                if nonNegative && err <= rtol && _rk_anynegative(ynew, idxNN)
                    errNN = _ode_infnormw(max.(0, -real.(ynew[idxNN])), thrNN)
                    if errNN > rtol
                        err = errNN
                        NNreject = true
                    end
                end
            end
            finite_trial = isfinite(err) && all(isfinite, ynew)
            if !finite_trial || err > rtol
                nfailed += 1
                if absh <= hmin
                    cheb_warn("MATLAB:$(m.name):IntegrationTolNotMet",
                        "Failure at t=$(t).  Unable to meet integration tolerances " *
                        "without reducing the step size below the smallest value " *
                        "allowed ($(hmin)) at time t.")
                    stats = MStruct(nsteps = nsteps, nfailed = nfailed, nfevals = a.nfe[])
                    T = eltype(work.F)
                    idata = _rk_idata(m, f3d, hstep, idxNN, neq, T)
                    return _ode_finish(a, out, ev, stats, idata, nargout; T = T)
                end
                if nofailed
                    nofailed = false
                    if NNreject && finite_trial
                        absh = max(hmin, 0.5 * absh)
                    else
                        ratio = finite_trial ? rtol / err : 0.0
                        reduction = step_power(ratio, pow)::S
                        absh = max(hmin, absh * max(m.failfac, 0.8 * reduction))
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

        tstep, ystep, hstp = t, y, h
        tend, yend = tnew, ynew
        dense_ready = m.fsal && m.nextra == 0
        function extend_step!()
            dense_ready && return
            if !m.fsal
                _rk_store_stage!(work, m.s+1, fcn(tend, yend))
            end
            coeff_scale, state_scale = m.fsal ? (hstp, 1.0) : (1.0, hstp)
            for j in (m.s + (m.fsal ? 1 : 2)):nst
                _rk_comb!(work.inc, work.F, view(m.A, j, :), j - 1, coeff_scale)
                work.ytmp .= ystep .+ state_scale .* work.inc
                _rk_store_stage!(work, j, fcn(tstep + hstp * m.c[j], work.ytmp))
            end
            dense_ready = true
            return
        end

        if out.mode == :sol
            # Keep every continuous extension for a subsequent deval call.
            extend_step!()
            push!(f3d, copy(work.F))
            push!(hstep, hstp)
        end
        if nonNegative
            ynew = copy(yend)
            ynew[idxNN] = max.(real.(ynew[idxNN]), 0)
        end
        ntrp = tt -> begin
            # Array output needs extra stages only for an interior point.
            extend_step!()
            return first(_rk_ntrp(m, tt, tstep, ystep, hstp, work.F, idxNN))
        end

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
        # (for a step truncated by a terminal event, the refined output points
        # lie in [t, te] and use the interpolant of the full step)
        outstop = _ode_output_step!(out, ntrp, t, tnew, ynew, stop)
        outstop && (done = true)
        done && break

        if nofailed
            temp = 1.25 * (step_power(err / rtol, pow)::S)
            if temp > 0.2
                absh = absh / temp
            else
                absh = 5.0 * absh
            end
        end
        t = tnew
        y = convert(Vector{eltype(work.F)}, ynew)
        if normcontrol
            normy = norm(ynew)
        end
        if m.fsal
            work.F[:, 1] = work.F[:, m.s]
        else
            # The interpolating endpoint stage is optional in array output.
            _rk_store_stage!(work, 1, fcn(t, y))
        end
    end
    stats = MStruct(nsteps = nsteps, nfailed = nfailed, nfevals = a.nfe[], tfinal = tfinal)
    T = eltype(work.F)
    idata = _rk_idata(m, f3d, hstep, idxNN, neq, T)
    return _ode_finish(a, out, ev, stats, idata, nargout; T = T)
end

_rk_anynegative(y, idxNN) = any(i -> real(y[i]) < 0, idxNN)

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
Base.@nospecializeinfer ode45(@nospecialize(odefun), tspan, y0, options = nothing, extras...; nargout::Int = 1) =
    _ode_explicit_rk(_RK_DP5, odefun, tspan, y0, options, extras, nargout)

"""
    ode23(odefun, tspan, y0, opts = nothing; nargout = 1)

MATLAB-compatible Bogacki-Shampine 3(2) solver.  Same interface as
[`ode45`](@ref) (default Refine = 1).
"""
Base.@nospecializeinfer ode23(@nospecialize(odefun), tspan, y0, options = nothing, extras...; nargout::Int = 1) =
    _ode_explicit_rk(_RK_BS3, odefun, tspan, y0, options, extras, nargout)

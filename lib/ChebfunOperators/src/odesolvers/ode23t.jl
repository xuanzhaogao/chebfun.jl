# ode23t: trapezoidal rule with a "free" interpolant for moderately stiff
# ODEs and index-1 DAEs M(t,y) y' = f(t,y) (cf. Shampine, Reichelt &
# Kierzenka, "Solving index-1 DAEs in MATLAB and Simulink", SIAM Review 41
# (1999), and Hosea & Shampine, "Analysis and implementation of TR-BDF2",
# Appl. Numer. Math. 20 (1996)).
#
# The method is formulated in terms of the scaled derivatives z = h*y':
#   M z_{n+1} = h f(t_{n+1}, y_n + (z_n + z_{n+1})/2),
#   y_{n+1}   = y_n + (z_n + z_{n+1})/2,
# solved by a simplified Newton iteration with iteration matrix M - (h/2) J.
# As in MATLAB, the very first step is a backward Euler step
# (y_1 = y_0 + z_1) and the initial step size is chosen from an estimate of
# y''(t0).  The local error of the TR is estimated with Milne's device from
# the difference between y_{n+1} and the value predicted by extrapolating the
# interpolant of the previous step (for the TR the local error is 1/6 of that
# difference).  The continuous extension is the cubic Hermite interpolant in
# (y_n, z_n, y_{n+1}, z_{n+1}) (a quadratic for TR steps).

# Cubic Hermite interpolant with scaled derivatives z, znew.
function _ode23t_ntrp(tint, t, y, tnew, ynew, h, z, znew, idxNN::Vector{Int} = Int[])
    s = (tint - t) / h
    d = ynew .- y
    c2 = 3 .* d .- 2 .* z .- znew
    c3 = z .+ znew .- 2 .* d
    yi = y .+ s .* (z .+ s .* (c2 .+ s .* c3))
    ypi = (z .+ s .* (2 .* c2 .+ 3 .* s .* c3)) ./ h
    if !isempty(idxNN)
        for i in idxNN
            if real(yi[i]) < 0
                yi[i] = 0
                ypi[i] = max(real(ypi[i]), 0)
            end
        end
    end
    return yi, ypi
end

function _ode23t_deval(sol::MStruct, i::Int, tt::Real, wantyp::Bool)
    id = sol.idata
    x = vec(sol.x)
    t = x[i]
    y = sol.y[:, i]
    tnew = isfield(id, :tstep) ? id.tstep[i] : x[i+1]
    ynew = isfield(id, :ystep) ? id.ystep[:, i] : sol.y[:, i+1]
    h = tnew - t
    idxNN = isfield(id, :idxNonNegative) ? id.idxNonNegative : Int[]
    # MATLAB layout: column i+1 of z/znew holds the data of step i
    return _ode23t_ntrp(tt, t, y, tnew, ynew, h, id.z[:, i+1], id.znew[:, i+1], idxNN)
end

# Extrapolation of the "free" (quadratic) interpolant of the previous step
#   y(t_{n-1} + s hp) = y_{n-1} + s zp + s^2 (znp - zp)/2
# to t_n + h: returns the predicted y_{n+1} and z_{n+1} = h y'(t_{n+1}).
function _ode23t_quadpred(yprev, zprev, znprev, hprev, h)
    s = 1 + h / hprev
    ypred = yprev .+ s .* zprev .+ (s^2 / 2) .* (znprev .- zprev)
    zpred = (h / hprev) .* (zprev .+ s .* (znprev .- zprev))
    return ypred, zpred
end

const _ODE23T_DEBUG = Ref(false)
const _ODE23T_EXTRAP = Ref(false)   # predictor: extrapolated z (true) or z_n (false)

# Step-size control constants
const _TR_SAFETY = Ref(0.7)      # safety factor on the optimal step
const _TR_MINGROW = Ref(1.2)     # increase the step only by at least this factor
const _TR_MAXGROW = Ref(5.0)     # largest increase
const _TR_MINSHRINK = Ref(0.1)   # largest decrease after a failure

"""
    ode23t(odefun, tspan, y0, opts = nothing; nargout = 1)

MATLAB-compatible trapezoidal-rule solver for moderately stiff ODEs and
index-1 DAEs `M(t, y) y' = f(t, y)` (singular mass matrices allowed).
Options as [`ode15s`](@ref) (except MaxOrder/BDF).  Default Refine = 1.
"""
Base.@nospecializeinfer function ode23t(
    @nospecialize(odefun), tspan, y0, options = nothing, extras...; nargout::Int = 1)
    a = _ode_arguments("ode23t", odefun, tspan, y0, options, extras; explicit_mass = false)
    T = a.T
    fcn = a.fcn
    neq = a.neq
    t0, tfinal, tdir = a.t0, a.tfinal, a.tdir
    rtol, threshold, normcontrol = a.rtol, a.threshold, a.normcontrol
    hmax = a.hmax
    idxNN = _ode_nonnegative(a, a.options)
    nonNegative = !isempty(idxNN)
    thrNN = nonNegative ? (length(threshold) == 1 ? fill(threshold[1], length(idxNN)) :
                           threshold[idxNN]) : Float64[]
    maxit = 4
    ev = _ode_events_init(a, T)

    t = t0
    y = copy(a.y0)
    f0 = copy(a.f0)
    npds = 0
    ndecomps = 0
    nsolves = 0
    if nonNegative
        fcnNN = fcn
        fcn = (tt, yy) -> begin
            fy = fcnNN(tt, yy)
            for i in idxNN
                (real(yy[i]) <= 0) && (fy[i] = max(real(fy[i]), 0))
            end
            fy
        end
        for i in idxNN
            (real(y[i]) <= 0) && (f0[i] = max(real(f0[i]), 0))
        end
    end

    jac = _ode_jac_init(a)
    Mt = _ode_mass(a, t0, y)
    DAE = _ode_isdae(a, Mt)
    dfdy = _ode_jac_eval(jac, a, fcn, t, y, f0)
    npds += 1
    Jcurrent = true
    if DAE
        y, yp, f0 = _ode_daeic(a, fcn, t0, y, f0, Mt, dfdy, rtol)
        if a.Mtype >= 2
            Mt = _ode_mass(a, t0, y)
        end
    else
        yp = Mt === nothing ? copy(f0) : (Matrix(Mt) \ f0)
    end
    out = _ode_output_init(merge(a, (y0 = y,)), nargout, 1)

    # Initial step size (y'' based: error of the first, backward Euler, step)
    hmin = 16 * eps(t)
    htspan = abs(tfinal - t0)
    if a.htry === nothing
        absh = min(hmax, htspan)
        if normcontrol
            wtn = max(norm(y), threshold[1])
            rh = 1.43 * (norm(yp) / wtn) / sqrt(rtol)
        else
            wt = _ode_maxabsthr(y, threshold)
            rh = 1.43 * _ode_infnormw(yp, wt) / sqrt(rtol)
        end
        if absh * rh > 1
            absh = 1 / rh
        end
        absh = max(absh, hmin)
        if !DAE
            h = tdir * absh
            tdel = (t + tdir * min(sqrt(eps()) * max(abs(t), abs(t + h)), absh)) - t
            f1 = fcn(t + tdel, y)
            dfdt = (f1 .- f0) ./ tdel
            DfDt = dfdt .+ dfdy * yp
            if Mt !== nothing
                DfDt = Matrix(Mt) \ DfDt
            end
            if normcontrol
                rh = 1.43 * sqrt(0.5 * (norm(DfDt) / wtn) / rtol)
            else
                rh = 1.43 * sqrt(0.5 * _ode_infnormw(DfDt, wt) / rtol)
            end
            absh = min(hmax, htspan)
            if absh * rh > 1
                absh = 1 / rh
            end
            absh = max(absh, hmin)
        end
    else
        absh = min(hmax, max(hmin, a.htry))
    end

    yp0 = yp                 # y'(t) (unscaled derivative at the current point)
    # previous step data (for the TR error estimate)
    have_prev = false
    yprev = y; zprev = yp0; znprev = yp0; hprev = 1.0
    order = 1                # 1: backward Euler (first step), 2: TR
    nconh = 0                # steps taken since the last change of h
    LUc = NaN                # c of the factored iteration matrix M - c J
    LUf = nothing
    havrate = false
    rate = 0.0

    nsteps = 0
    nfailed = 0
    zs = Vector{T}[zeros(T, neq)]
    zns = Vector{T}[zeros(T, neq)]
    tstepv = Float64[]
    ystepv = Vector{T}[]
    done = false
    err = 0.0
    ynew = y
    zn = yp0
    zstart = yp0
    tnew = t
    hcap = Inf                # cap on |h| after a Newton convergence failure
    ncap = 0
    nhist = 0                 # number of completed steps (history for the predictor)
    yprev2 = y; hprev2 = 1.0

    wtvec(y1, y2) = normcontrol ? fill(max(max(norm(y1), norm(y2)), threshold[1]), neq) :
                    _ode_errwt(y1, y2, threshold)
    errnorm(v, w) = normcontrol ? norm(v) / w[1] : _ode_infnormw(v, w)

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
            gotynew = false
            while !gotynew
                tnew = t + h
                if done
                    tnew = tfinal
                end
                h = tnew - t
                zstart = h .* yp0
                gam = order == 1 ? 1.0 : 0.5
                # (the iteration matrix is refactored only when |h| or the
                # order change, not when h is "purified" at the step end)
                c = gam * tdir * absh
                if c != LUc
                    Miter = _ode_itermat(Mt, c, dfdy)
                    LUf = _ode_lu(Miter)
                    ndecomps += 1
                    LUc = c
                    havrate = false
                end
                # predictor for z_{n+1}
                if have_prev
                    # predict y_{n+1} by extrapolating the interpolant and
                    # take the z_{n+1} consistent with it through the TR
                    # relation (robust when z oscillates, i.e. for stiff
                    # components)
                    ypr, zpr = _ode23t_quadpred(yprev, zprev, znprev, hprev, h)
                    if !_ODE23T_EXTRAP[] && nhist >= 2
                        # quadratic through y_{n-2}, y_{n-1}, y_n
                        x0 = -(hprev + hprev2); x1 = -hprev; xx = h
                        l0 = (xx - x1) * xx / ((x0 - x1) * x0)
                        l1 = (xx - x0) * xx / ((x1 - x0) * x1)
                        l2 = (xx - x0) * (xx - x1) / (x0 * x1)
                        ypr = l0 .* yprev2 .+ l1 .* yprev .+ l2 .* y
                    end
                    zn = _ODE23T_EXTRAP[] ? zpr : (2 .* (ypr .- y) .- zstart)
                else
                    zn = copy(zstart)
                end
                ynew = order == 1 ? (y .+ zn) : (y .+ 0.5 .* (zstart .+ zn))
                Mtnew = a.Mtype == 2 ? _ode_mass(a, tnew, ynew) : Mt
                w = wtvec(y, ynew)
                minnrm = 100 * eps() * errnorm(ynew, w)
                tooslow = false
                oldnrm = 0.0
                for it in 1:maxit
                    if a.Mtype >= 3
                        Mtnew = _ode_mass(a, tnew, ynew)
                    end
                    fnew = fcn(tnew, ynew)
                    rhs = h .* fnew .- (Mtnew === nothing ? zn : Mtnew * zn)
                    del = LUf \ rhs
                    nsolves += 1
                    zn = zn .+ del
                    ynew = order == 1 ? (y .+ zn) : (y .+ 0.5 .* (zstart .+ zn))
                    newnrm = errnorm(gam .* del, w)
                    _ODE23T_DEBUG[] && println("   it=$it newnrm/rtol=$(newnrm/rtol) havrate=$havrate rate=$rate")
                    if newnrm <= minnrm
                        gotynew = true
                        break
                    elseif it == 1
                        if havrate
                            errit = newnrm * rate / (1 - rate)
                            if errit <= 0.05 * rtol
                                gotynew = true
                                break
                            end
                        else
                            rate = 0.0
                        end
                    elseif newnrm > 0.9 * oldnrm
                        tooslow = true
                        break
                    else
                        rate = max(0.9 * rate, newnrm / oldnrm)
                        havrate = true
                        errit = newnrm * rate / (1 - rate)
                        if errit <= 0.5 * rtol
                            gotynew = true
                            break
                        elseif it == maxit
                            tooslow = true
                            break
                        elseif 0.5 * rtol < errit * rate^(maxit - it)
                            tooslow = true
                            break
                        end
                    end
                    oldnrm = newnrm
                end
                if !gotynew
                    _ODE23T_DEBUG[] && println("t=$t h=$h Newton failure, Jcurrent=$Jcurrent")
                    nfailed += 1
                    if !Jcurrent
                        fty = fcn(t, y)
                        dfdy = _ode_jac_eval(jac, a, fcn, t, y, fty)
                        npds += 1
                        Jcurrent = true
                        LUc = NaN
                    elseif absh <= hmin
                        cheb_warn("MATLAB:ode23t:IntegrationTolNotMet",
                            "Failure at t=$(t).  Unable to meet integration tolerances " *
                            "without reducing the step size below the smallest value " *
                            "allowed ($(hmin)) at time t.")
                        stats = MStruct(nsteps = nsteps, nfailed = nfailed, nfevals = a.nfe[],
                                        npds = npds, ndecomps = ndecomps, nsolves = nsolves)
                        idata = _ode23t_idata(zs, zns, tstepv, ystepv, idxNN, neq, T)
                        return _ode_finish(a, out, ev, stats, idata, nargout)
                    else
                        # remember the step size at which the iteration
                        # failed and do not try it again for a while
                        hcap = 0.9 * absh
                        ncap = 0
                        absh = max(0.3 * absh, hmin)
                        h = tdir * absh
                        done = false
                        nconh = 0
                    end
                end
            end

            # local error estimate
            # The raw estimate is filtered with the iteration matrix,
            # est = (M - c J) \ (M * raw), so that it stays meaningful for
            # stiff components (cf. Hosea & Shampine 1996).
            w = wtvec(y, ynew)
            if order == 1
                raw = (ynew .- (y .+ zstart)) ./ 2
            else
                ypred, _ = _ode23t_quadpred(yprev, zprev, znprev, hprev, h)
                raw = (ynew .- ypred) ./ 6
            end
            Mx = a.Mtype <= 1 ? Mt : _ode_mass(a, tnew, ynew)
            Mraw = Mx === nothing ? raw : Mx * raw
            est = LUf \ Mraw
            nsolves += 1
            err = errnorm(est, w)
            NNreject = false
            if nonNegative && err <= rtol && any(i -> real(ynew[i]) < 0, idxNN)
                errNN = norm(max.(0, -real.(ynew[idxNN])) ./ thrNN, Inf)
                if errNN > rtol
                    err = errNN
                    NNreject = true
                end
            end
            _ODE23T_DEBUG[] && println("t=$t h=$h order=$order err/rtol=$(err/rtol) ",
                                       "raw/rtol=$(errnorm(raw, w)/rtol) nsteps=$nsteps")
            if err > rtol
                nfailed += 1
                if absh <= hmin
                    cheb_warn("MATLAB:ode23t:IntegrationTolNotMet",
                        "Failure at t=$(t).  Unable to meet integration tolerances " *
                        "without reducing the step size below the smallest value " *
                        "allowed ($(hmin)) at time t.")
                    stats = MStruct(nsteps = nsteps, nfailed = nfailed, nfevals = a.nfe[],
                                    npds = npds, ndecomps = ndecomps, nsolves = nsolves)
                    idata = _ode23t_idata(zs, zns, tstepv, ystepv, idxNN, neq, T)
                    return _ode_finish(a, out, ev, stats, idata, nargout)
                end
                if nofailed && !NNreject
                    nofailed = false
                    p = order == 1 ? 1 / 2 : 1 / 3
                    absh = max(hmin, absh * max(_TR_MINSHRINK[], _TR_SAFETY[] * (rtol / err)^p))
                else
                    nofailed = false
                    absh = max(hmin, 0.5 * absh)
                end
                h = tdir * absh
                done = false
                nconh = 0
            else
                break
            end
        end
        nsteps += 1
        if nonNegative
            for i in idxNN
                real(ynew[i]) < 0 && (ynew[i] = 0)
            end
        end

        tst, yst, hst, zst, znst = t, y, h, zstart, zn
        ntrp = tt -> _ode23t_ntrp(tt, tst, yst, tnew, ynew, hst, zst, znst, idxNN)[1]
        push!(zs, zstart); push!(zns, zn); push!(tstepv, tnew); push!(ystepv, copy(ynew))

        stop = false
        tout_new = tnew
        yout_new = ynew
        if ev !== nothing
            te, ye, ie, vnew, stop = _ode_zero(ntrp, ev, t, y, tnew, ynew, t0)
            append!(ev.te, te); append!(ev.ye, ye); append!(ev.ie, ie)
            ev.v = vnew
            if stop
                tout_new = te[end]
                yout_new = ye[end]
                done = true
            end
        end
        outstop = _ode_output_step!(out, ntrp, t, tout_new, yout_new, stop)
        outstop && (done = true)
        done && break

        # new step size
        nconh += 1
        if order == 1
            order = 2
            absh = 2 * absh
            nconh = 0
        elseif nofailed
            q = err == 0 ? Inf : (rtol / err)^(1 / 3)
            hopt = absh * min(_TR_MAXGROW[], _TR_SAFETY[] * q)
            ncap += 1
            if ncap > 10
                hcap = Inf
            end
            hopt > absh && (hopt = max(absh, min(hopt, hcap)))
            if hopt < absh || (hopt >= _TR_MINGROW[] * absh && nconh >= 2)
                absh = hopt
                nconh = 0
            end
        end
        have_prev = true
        if nhist >= 1
            yprev2, hprev2 = yprev, hprev
        end
        nhist += 1
        yprev, zprev, znprev, hprev = y, zstart, zn, h
        yp0 = zn ./ h
        t = tnew
        y = ynew
        Jcurrent = jac.constant
        if a.Mtype >= 2
            Mt = _ode_mass(a, t, y)
            LUc = NaN
        end
    end
    stats = MStruct(nsteps = nsteps, nfailed = nfailed, nfevals = a.nfe[],
                    npds = npds, ndecomps = ndecomps, nsolves = nsolves)
    idata = _ode23t_idata(zs, zns, tstepv, ystepv, idxNN, neq, T)
    return _ode_finish(a, out, ev, stats, idata, nargout)
end

function _ode23t_idata(zs, zns, tstepv, ystepv, idxNN, neq, T)
    return MStruct(z = _ode_ymat(T, zs, neq), znew = _ode_ymat(T, zns, neq),
                   tstep = copy(tstepv), ystep = _ode_ymat(T, ystepv, neq),
                   idxNonNegative = idxNN)
end

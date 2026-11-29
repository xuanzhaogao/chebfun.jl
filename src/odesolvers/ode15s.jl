# ode15s: variable-order (1..5) quasi-constant step size NDF/BDF solver for
# stiff problems and index-1 DAEs, following Shampine & Reichelt, "The MATLAB
# ODE Suite", SIAM J. Sci. Comput. 18 (1997), Sec. 2 (Klopfenstein-Shampine
# numerical differentiation formulas in backward-difference form, simplified
# Newton iteration, step size changes by interpolation of the differences).

const _NDF_G = [1, 3/2, 11/6, 25/12, 137/60]
const _NDF_KAPPA = [-37/200, -1/9, -0.0823, -0.0415, 0]
const _NDF_DIFU = [-1 -2 -3 -4 -5
                   0 1 3 6 10
                   0 0 -1 -4 -10
                   0 0 0 1 5
                   0 0 0 0 -1]

# Interpolation (backward differences at the end t of a step of size h).
function _ode15s_ntrp(tint, t, y, h, dif::AbstractMatrix, k::Int, idxNN::Vector{Int} = Int[])
    s = (tint - t) / h
    T = eltype(dif)
    yi = Vector{T}(y)
    ypi = zeros(T, length(y))
    if k == 1
        @views yi .+= dif[:, 1] .* s
        @views ypi .= dif[:, 1] ./ h
    else
        # Newton backward-difference polynomial:
        # y(t + s h) = y + sum_j dif_j * prod_{i=1}^j (s + i - 1)/i
        c = 1.0
        dc = 0.0       # derivative of c w.r.t. s
        for j in 1:k
            fj = (s + j - 1) / j
            dc = dc * fj + c / j
            c = c * fj
            @views yi .+= dif[:, j] .* c
            @views ypi .+= dif[:, j] .* (dc / h)
        end
    end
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

function _ode15s_deval(sol::MStruct, i::Int, tt::Real, wantyp::Bool)
    id = sol.idata
    x = vec(sol.x)
    tend = isfield(id, :tstep) ? id.tstep[i] : x[i+1]
    yend = isfield(id, :ystep) ? id.ystep[:, i] : sol.y[:, i+1]
    h = isfield(id, :hstep) ? id.hstep[i] : x[i+1] - x[i]
    idxNN = isfield(id, :idxNonNegative) ? id.idxNonNegative : Int[]
    return _ode15s_ntrp(tt, tend, yend, h, view(id.dif3d, :, :, i), Int(id.kvec[i]), idxNN)
end

# LU of the iteration matrix  Mt - c * dfdy
_ode_itermat(Mt, c, dfdy) = Mt === nothing ? (I - c * dfdy) : (Mt - c * dfdy)
function _ode_lu(A)
    A isa SparseMatrixCSC && return lu(A)
    return lu(Matrix(A); check = false)
end

"""
    ode15s(odefun, tspan, y0, opts = nothing; nargout = 1)

MATLAB-compatible variable-order NDF/BDF solver for stiff ODEs and index-1
DAEs `M(t, y) y' = f(t, y)`.  Options as [`ode45`](@ref) plus Jacobian
(matrix or `J(t, y)`), JConstant, Vectorized, Mass, MassSingular
(`"yes"/"no"/"maybe"`), MStateDependence, MaxOrder (5), BDF (`"on"` uses
BDFs instead of NDFs).  Default Refine = 1.
"""
function ode15s(odefun, tspan, y0, options = nothing, extras...; nargout::Int = 1)
    a = _ode_arguments("ode15s", odefun, tspan, y0, options, extras; explicit_mass = false)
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
    maxk = Int(odeget(a.options, "MaxOrder", 5))
    (1 <= maxk <= 5) || cheb_error("MATLAB:ode15s:InvalidMaxOrder", "MaxOrder must be 1, 2, 3, 4, or 5.")
    bdf = _ode_onoff(odeget(a.options, "BDF", "off"))
    kappa = bdf ? zeros(5) : _NDF_KAPPA
    G = _NDF_G
    invGa = 1 ./ (G .* (1 .- kappa))
    erconst = kappa .* G .+ 1 ./ (2:6)
    difU = _NDF_DIFU[1:maxk, 1:maxk]
    maxit = 4

    ev = _ode_events_init(a, T)

    t = t0
    y = copy(a.y0)
    f0 = copy(a.f0)
    npds = 0
    ndecomps = 0
    nsolves = 0

    jac = _ode_jac_init(a)
    Mt = _ode_mass(a, t0, y)
    DAE = _ode_isdae(a, Mt)
    Mconstant = a.Mtype <= 1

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

    # Jacobian at (t0, y0)
    dfdy = _ode_jac_eval(jac, a, fcn, t, y, f0)
    npds += 1
    Jcurrent = true

    if DAE
        y, yp, f0 = _ode_daeic(a, fcn, t0, y, f0, Mt, jac, rtol)
        if a.Mtype >= 2
            Mt = _ode_mass(a, t0, y)
        end
        dfdy = _ode_jac_eval(jac, a, fcn, t, y, f0)
        npds += 1
    else
        yp = Mt === nothing ? copy(f0) : (Matrix(Mt) \ f0)
    end
    out = _ode_output_init(merge(a, (y0 = y,)), nargout, 1)

    # Initial step size
    hmin = 16 * eps(t)
    htspan = abs(tfinal - t0)
    htry = a.htry
    if htry === nothing
        absh = min(hmax, htspan)
        if normcontrol
            wtn = max(norm(y), threshold[1])
            rh = 1.25 * (norm(yp) / wtn) / sqrt(rtol)
        else
            wt = _ode_maxabsthr(y, threshold)
            rh = 1.25 * _ode_infnormw(yp, wt) / sqrt(rtol)
        end
        if absh * rh > 1
            absh = 1 / rh
        end
        absh = max(absh, hmin)
        if !DAE
            # The error of BDF1 is 0.5*h^2*y''(t): estimate y'' and pick h.
            h = tdir * absh
            tdel = (t + tdir * min(sqrt(eps()) * max(abs(t), abs(t + h)), absh)) - t
            f1 = fcn(t + tdel, y)
            dfdt = (f1 .- f0) ./ tdel
            DfDt = dfdt .+ dfdy * yp
            if Mt !== nothing
                DfDt = Matrix(Mt) \ DfDt
            end
            if normcontrol
                rh = 1.25 * sqrt(0.5 * (norm(DfDt) / wtn) / rtol)
            else
                rh = 1.25 * sqrt(0.5 * _ode_infnormw(DfDt, wt) / rtol)
            end
            absh = min(hmax, htspan)
            if absh * rh > 1
                absh = 1 / rh
            end
            absh = max(absh, hmin)
        end
    else
        absh = min(hmax, max(hmin, htry))
    end
    h = tdir * absh

    # Initialize the difference array
    k = 1
    klast = k
    abshlast = absh
    dif = zeros(T, neq, maxk + 2)
    dif[:, 1] = h * yp
    hinvGak = h * invGa[k]
    nconhk = 0
    Miter = _ode_itermat(Mt, hinvGak, dfdy)
    LUf = _ode_lu(Miter)
    ndecomps += 1
    havrate = false
    rate = 0.0

    nsteps = 0
    nfailed = 0
    kvec = Int[]
    dif3d = Matrix{T}[]
    tstepv = Float64[]
    ystepv = Vector{T}[]
    hstepv = Float64[]
    done = false
    at_hmin = false
    err = 0.0
    invwt = ones(neq)
    ynew = y
    tnew = t

    function rescale_dif!(ratio)
        K = 1:k
        R = zeros(maxk, maxk)
        for jj in 1:maxk, ii in 1:maxk
            R[ii, jj] = (ii - 1 - jj * ratio) / ii
        end
        R = cumprod(R, dims = 1)
        RU = R * difU
        dif[:, K] = dif[:, K] * RU[K, K]
    end

    while !done
        hmin = 16 * eps(t)
        absh = min(hmax, max(hmin, absh))
        if absh == hmin
            if at_hmin
                absh = abshlast
            end
            at_hmin = true
        else
            at_hmin = false
        end
        h = tdir * absh
        if 1.1 * absh >= abs(tfinal - t)
            h = tfinal - t
            absh = abs(h)
            done = true
        end
        if absh != abshlast || k != klast
            rescale_dif!(absh / abshlast)
            hinvGak = h * invGa[k]
            nconhk = 0
            Miter = _ode_itermat(Mt, hinvGak, dfdy)
            LUf = _ode_lu(Miter)
            ndecomps += 1
            havrate = false
        end

        nofailed = true
        difkp1 = zeros(T, neq)
        Mtnew = Mt
        while true
            gotynew = false
            while !gotynew
                K = 1:k
                psi = dif[:, K] * (G[K] .* invGa[k])
                tnew = t + h
                if done
                    tnew = tfinal
                end
                h = tnew - t
                pred = y .+ vec(sum(dif[:, K], dims = 2))
                ynew = copy(pred)
                fill!(difkp1, 0)
                if normcontrol
                    normynew = norm(ynew)
                    invwt = fill(1 / max(max(norm(y), normynew), threshold[1]), neq)
                    minnrm = 100 * eps() * (normynew * invwt[1])
                else
                    invwt = 1 ./ _ode_errwt(y, ynew, threshold)
                    minnrm = 100 * eps() * norm(ynew .* invwt, Inf)
                end
                if a.Mtype == 2
                    Mtnew = _ode_mass(a, tnew, ynew)
                end
                tooslow = false
                oldnrm = 0.0
                iter = 0
                for it in 1:maxit
                    iter = it
                    if a.Mtype >= 3
                        Mtnew = _ode_mass(a, tnew, ynew)
                    end
                    fnew = fcn(tnew, ynew)
                    rhs = hinvGak .* fnew .- (Mtnew === nothing ? (psi .+ difkp1) : Mtnew * (psi .+ difkp1))
                    del = LUf \ rhs
                    nsolves += 1
                    newnrm = normcontrol ? norm(del) * invwt[1] : norm(del .* invwt, Inf)
                    difkp1 .+= del
                    ynew = pred .+ difkp1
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
                if !gotynew && !tooslow
                    tooslow = true
                end
                if tooslow
                    nfailed += 1
                    if !Jcurrent || !(Mconstant || a.Mtype == 2)
                        if !Jcurrent
                            fty = fcn(t, y)
                            dfdy = _ode_jac_eval(jac, a, fcn, t, y, fty)
                            npds += 1
                            Jcurrent = true
                        end
                    elseif absh <= hmin
                        cheb_warn("MATLAB:ode15s:IntegrationTolNotMet",
                            "Failure at t=$(t).  Unable to meet integration tolerances " *
                            "without reducing the step size below the smallest value " *
                            "allowed ($(hmin)) at time t.")
                        stats = MStruct(nsteps = nsteps, nfailed = nfailed, nfevals = a.nfe[],
                                        npds = npds, ndecomps = ndecomps, nsolves = nsolves)
                        idata = _ode15s_idata(kvec, dif3d, tstepv, ystepv, hstepv, idxNN, neq, maxk, T)
                        return _ode_finish(a, out, ev, stats, idata, nargout)
                    else
                        abshlast = absh
                        absh = max(0.3 * absh, hmin)
                        h = tdir * absh
                        done = false
                        rescale_dif!(absh / abshlast)
                        hinvGak = h * invGa[k]
                        nconhk = 0
                    end
                    Miter = _ode_itermat(Mt, hinvGak, dfdy)
                    LUf = _ode_lu(Miter)
                    ndecomps += 1
                    havrate = false
                end
            end

            # difkp1 is the backward difference of ynew of order k+1
            if normcontrol
                err = (norm(difkp1) * invwt[1]) * erconst[k]
            else
                err = norm(difkp1 .* invwt, Inf) * erconst[k]
            end
            NNreject = false
            if nonNegative && err <= rtol && any(i -> real(ynew[i]) < 0, idxNN)
                errNN = norm(max.(0, -real.(ynew[idxNN])) ./ thrNN, Inf)
                if errNN > rtol
                    err = errNN
                    NNreject = true
                end
            end
            if err > rtol
                nfailed += 1
                if absh <= hmin
                    cheb_warn("MATLAB:ode15s:IntegrationTolNotMet",
                        "Failure at t=$(t).  Unable to meet integration tolerances " *
                        "without reducing the step size below the smallest value " *
                        "allowed ($(hmin)) at time t.")
                    stats = MStruct(nsteps = nsteps, nfailed = nfailed, nfevals = a.nfe[],
                                    npds = npds, ndecomps = ndecomps, nsolves = nsolves)
                    idata = _ode15s_idata(kvec, dif3d, tstepv, ystepv, hstepv, idxNN, neq, maxk, T)
                    return _ode_finish(a, out, ev, stats, idata, nargout)
                end
                abshlast = absh
                if nofailed
                    nofailed = false
                    if NNreject
                        hopt = 0.5 * absh
                    else
                        hopt = absh * max(0.1, 0.833 * (rtol / err)^(1 / (k + 1)))
                        if k > 1
                            if normcontrol
                                errkm1 = (norm(dif[:, k] .+ difkp1) * invwt[1]) * erconst[k-1]
                            else
                                errkm1 = norm((dif[:, k] .+ difkp1) .* invwt, Inf) * erconst[k-1]
                            end
                            hkm1 = absh * max(0.1, 0.769 * (rtol / errkm1)^(1 / k))
                            if hkm1 > hopt
                                hopt = min(absh, hkm1)
                                k -= 1
                            end
                        end
                    end
                    absh = max(hmin, hopt)
                else
                    absh = max(hmin, 0.5 * absh)
                end
                h = tdir * absh
                if absh < abshlast
                    done = false
                end
                rescale_dif!(absh / abshlast)
                hinvGak = h * invGa[k]
                nconhk = 0
                Miter = _ode_itermat(Mt, hinvGak, dfdy)
                LUf = _ode_lu(Miter)
                ndecomps += 1
                havrate = false
            else
                break
            end
        end
        nsteps += 1

        dif[:, k+2] = difkp1 .- dif[:, k+1]
        dif[:, k+1] = difkp1
        for j in k:-1:1
            @views dif[:, j] .+= dif[:, j+1]
        end
        if nonNegative
            for i in idxNN
                real(ynew[i]) < 0 && (ynew[i] = 0)
            end
        end

        difstep = copy(dif)
        kstep = k
        hstep = h
        tstep = tnew
        ystep = copy(ynew)
        ntrp = tt -> _ode15s_ntrp(tt, tstep, ystep, hstep, difstep, kstep, idxNN)[1]
        push!(kvec, k); push!(dif3d, difstep); push!(tstepv, tnew); push!(ystepv, ystep)
        push!(hstepv, h)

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

        klast = k
        abshlast = absh
        nconhk = min(nconhk + 1, maxk + 2)
        if nconhk >= k + 2
            temp = 1.2 * (err / rtol)^(1 / (k + 1))
            hopt = temp > 0.1 ? absh / temp : 10 * absh
            kopt = k
            if k > 1
                if normcontrol
                    errkm1 = (norm(dif[:, k]) * invwt[1]) * erconst[k-1]
                else
                    errkm1 = norm(dif[:, k] .* invwt, Inf) * erconst[k-1]
                end
                temp = 1.3 * (errkm1 / rtol)^(1 / k)
                hkm1 = temp > 0.1 ? absh / temp : 10 * absh
                if hkm1 > hopt
                    hopt = hkm1
                    kopt = k - 1
                end
            end
            if k < maxk
                if normcontrol
                    errkp1 = (norm(dif[:, k+2]) * invwt[1]) * erconst[k+1]
                else
                    errkp1 = norm(dif[:, k+2] .* invwt, Inf) * erconst[k+1]
                end
                temp = 1.4 * (errkp1 / rtol)^(1 / (k + 2))
                hkp1 = temp > 0.1 ? absh / temp : 10 * absh
                if hkp1 > hopt
                    hopt = hkp1
                    kopt = k + 1
                end
            end
            if hopt > absh
                absh = hopt
                if k != kopt
                    k = kopt
                end
            end
        end

        t = tnew
        y = ynew
        Jcurrent = jac.constant
        if a.Mtype >= 2
            Mt = _ode_mass(a, t, y)
        end
    end
    stats = MStruct(nsteps = nsteps, nfailed = nfailed, nfevals = a.nfe[],
                    npds = npds, ndecomps = ndecomps, nsolves = nsolves)
    idata = _ode15s_idata(kvec, dif3d, tstepv, ystepv, hstepv, idxNN, neq, maxk, T)
    return _ode_finish(a, out, ev, stats, idata, nargout)
end

function _ode15s_idata(kvec, dif3d, tstepv, ystepv, hstepv, idxNN, neq, maxk, T)
    n = length(dif3d)
    D = zeros(T, neq, maxk + 2, n)
    for k in 1:n
        D[:, :, k] = dif3d[k]
    end
    return MStruct(kvec = reshape(copy(kvec), 1, :), dif3d = D, tstep = copy(tstepv),
                   ystep = _ode_ymat(T, ystepv, neq), hstep = copy(hstepv),
                   idxNonNegative = idxNN)
end

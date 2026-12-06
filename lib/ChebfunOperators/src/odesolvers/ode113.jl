# ode113: variable-order (1..13) Adams-Bashforth-Moulton PECE solver.
#
# Implementation of the STEP/INTRP algorithm of Shampine & Gordon,
# "Computer Solution of Ordinary Differential Equations: the Initial Value
# Problem" (Freeman, 1975), modified-divided-difference form, with the error
# control of Shampine & Reichelt, "The MATLAB ODE Suite" (1997): weighted max
# norm with weights max(|y|, AbsTol/RelTol), test err <= RelTol.

const _ODE113_GSTAR = [0.5000, 0.0833, 0.0417, 0.0264, 0.0188, 0.0143, 0.0114,
                       0.00936, 0.00789, 0.00679, 0.00592, 0.00524, 0.00468]

# Interpolation (Shampine-Gordon INTRP) from the data stored at the end `t`
# of a step: y(tint) and y'(tint).
function _ode113_ntrp(tint, t, y, klast::Int, phi::AbstractMatrix, psi::AbstractVector,
                      idxNN::Vector{Int} = Int[])
    hi = tint - t
    ki = klast + 1
    g = zeros(ki)
    rho = zeros(ki)
    w = zeros(ki)
    g[1] = 1.0
    rho[1] = 1.0
    for i in 1:ki
        w[i] = 1 / i
    end
    term = 0.0
    for j in 2:ki
        psijm1 = psi[j-1]
        gamma = (hi + term) / psijm1
        eta = hi / psijm1
        for i in 1:ki+1-j
            w[i] = gamma * w[i] - eta * w[i+1]
        end
        g[j] = w[1]
        rho[j] = gamma * rho[j-1]
        term = psijm1
    end
    T = eltype(phi)
    yi = zeros(T, size(phi, 1))
    ypi = zeros(T, size(phi, 1))
    for j in ki:-1:1
        @views yi .+= g[j] .* phi[:, j]
        @views ypi .+= rho[j] .* phi[:, j]
    end
    yi = y .+ hi .* yi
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

function _ode113_deval(sol::MStruct, i::Int, tt::Real, wantyp::Bool)
    id = sol.idata
    x = vec(sol.x)
    # data stored at the end of step i (point x[i+1]); the solution there is
    # y(:, i+1) unless the step was truncated by an event.
    tend = isfield(id, :tstep) ? id.tstep[i] : x[i+1]
    yend = isfield(id, :ystep) ? id.ystep[:, i] : sol.y[:, i+1]
    idxNN = isfield(id, :idxNonNegative) ? id.idxNonNegative : Int[]
    return _ode113_ntrp(tt, tend, yend, Int(id.klastvec[i]), view(id.phi3d, :, :, i),
                        view(id.psi2d, :, i), idxNN)
end

"""
    ode113(odefun, tspan, y0, opts = nothing; nargout = 1)

MATLAB-compatible variable-order Adams-Bashforth-Moulton PECE solver
(Shampine-Gordon).  Same interface as [`ode45`](@ref) (default Refine = 1).
"""
Base.@nospecializeinfer function ode113(
    @nospecialize(odefun), tspan, y0, options = nothing, extras...; nargout::Int = 1)
    a = _ode_arguments("ode113", odefun, tspan, y0, options, extras)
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
    ev = _ode_events_init(a, T)
    out = _ode_output_init(a, nargout, 1)

    t = t0
    y = copy(a.y0)
    yp = copy(a.f0)
    if nonNegative
        for i in idxNN
            (real(y[i]) <= 0) && (yp[i] = max(real(yp[i]), 0))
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

    maxk = 12
    two = 2.0 .^ (1:13)
    gstar = _ODE113_GSTAR

    # Initial step size
    hmin = 16 * eps(t)
    htspan = abs(tfinal - t0)
    if a.htry === nothing
        absh = min(hmax, htspan)
        if normcontrol
            rh = (norm(yp) / max(norm(y), threshold[1])) / (0.25 * sqrt(rtol))
        else
            rh = _ode_infnormw(yp, _ode_maxabsthr(y, threshold)) / (0.25 * sqrt(rtol))
        end
        if absh * rh > 1
            absh = 1 / rh
        end
        absh = max(absh, hmin)
    else
        absh = min(hmax, max(hmin, a.htry))
    end

    # Initialize
    k = 1
    phi = zeros(T, neq, 14)
    phi[:, 1] = yp
    psi = zeros(12)
    alpha = zeros(12)
    beta = zeros(12)
    sigma = zeros(13)
    sigma[1] = 1
    w = zeros(12)
    v = zeros(12)
    g = zeros(13)
    g[1] = 1
    g[2] = 0.5
    hlast = 0.0
    klast = 0
    phase1 = true
    ns = 0

    nsteps = 0
    nfailed = 0
    phi3d = Matrix{T}[]
    psi2d = Vector{Float64}[]
    klastvec = Int[]
    tstepv = Float64[]
    ystepv = Vector{T}[]
    erk = 0.0; erkm1 = 0.0; erkm2 = 0.0
    p = similar(y)
    phikp1 = similar(y)
    done = false

    while !done
        hmin = 16 * eps(t)
        absh = min(hmax, max(hmin, absh))
        h = tdir * absh
        if 1.1 * absh >= abs(tfinal - t)
            h = tfinal - t
            absh = abs(h)
            done = true
        end

        failed = 0
        if normcontrol
            invwt = fill(1 / max(norm(y), threshold[1]), 1)
        else
            invwt = 1 ./ _ode_maxabsthr(y, threshold)
        end
        tlast = t
        knew = k
        while true
            # coefficients of the formulas for this step
            if h != hlast
                ns = 0
            end
            if ns <= klast
                ns += 1
            end
            if k >= ns
                beta[ns] = 1
                alpha[ns] = 1 / ns
                temp1 = h * ns
                sigma[ns+1] = 1
                for i in ns+1:k
                    temp2 = psi[i-1]
                    psi[i-1] = temp1
                    temp1 = temp2 + h
                    beta[i] = beta[i-1] * psi[i-1] / temp2
                    alpha[i] = h / temp1
                    sigma[i+1] = i * alpha[i] * sigma[i]
                end
                psi[k] = temp1
                # coefficients g
                if ns == 1
                    for iq in 1:k
                        v[iq] = 1 / (iq * (iq + 1))
                        w[iq] = v[iq]
                    end
                else
                    if k > klast
                        v[k] = 1 / (k * (k + 1))
                        for j in 1:ns-2
                            v[k-j] = v[k-j] - alpha[j+1] * v[k-j+1]
                        end
                    end
                    for iq in 1:k+1-ns
                        v[iq] = v[iq] - alpha[ns] * v[iq+1]
                        w[iq] = v[iq]
                    end
                    g[ns+1] = w[1]
                end
                for i in ns+2:k+1
                    for iq in 1:k+2-i
                        w[iq] = w[iq] - alpha[i-1] * w[iq+1]
                    end
                    g[i] = w[1]
                end
            end
            # change phi to phi star
            for i in ns+1:k
                @views phi[:, i] .*= beta[i]
            end
            # predict solution and differences
            @views phi[:, k+2] .= phi[:, k+1]
            @views phi[:, k+1] .= 0
            fill!(p, 0)
            for i in k:-1:1
                @views p .+= g[i] .* phi[:, i]
                @views phi[:, i] .+= phi[:, i+1]
            end
            p .= y .+ h .* p
            t = tlast + h
            if done
                t = tfinal
            end
            yp = fcn(t, p)
            # estimate errors at orders k, k-1, k-2
            @views phikp1 .= yp .- phi[:, 1]
            if normcontrol
                temp3 = norm(phikp1) * invwt[1]
                err = absh * (g[k] - g[k+1]) * temp3
                erk = absh * sigma[k+1] * gstar[k] * temp3
                erkm1 = k >= 2 ? absh * sigma[k] * gstar[k-1] * (norm(phi[:, k] .+ phikp1) * invwt[1]) : 0.0
                erkm2 = k >= 3 ? absh * sigma[k-1] * gstar[k-2] * (norm(phi[:, k-1] .+ phikp1) * invwt[1]) : 0.0
            else
                temp3 = _ode_infnormw(phikp1, 1 ./ invwt)
                err = absh * (g[k] - g[k+1]) * temp3
                erk = absh * sigma[k+1] * gstar[k] * temp3
                erkm1 = k >= 2 ? absh * sigma[k] * gstar[k-1] * _ode_infnormw(phi[:, k] .+ phikp1, 1 ./ invwt) : 0.0
                erkm2 = k >= 3 ? absh * sigma[k-1] * gstar[k-2] * _ode_infnormw(phi[:, k-1] .+ phikp1, 1 ./ invwt) : 0.0
            end
            knew = k
            if k == 2 && erkm1 <= 0.5 * erk
                knew = k - 1
            end
            if k > 2 && max(erkm1, erkm2) <= erk
                knew = k - 1
            end
            NNreject = false
            if nonNegative && err <= rtol && any(i -> real(p[i]) < 0, idxNN)
                # p is the prediction; the corrector is computed below.
                ytmp = p .+ (h * g[k+1]) .* phikp1
                if any(i -> real(ytmp[i]) < 0, idxNN)
                    errNN = _ode_infnormw(max.(0, -real.(ytmp[idxNN])), thrNN)
                    if errNN > rtol
                        err = errNN
                        NNreject = true
                    end
                end
            end
            if err > rtol
                nfailed += 1
                if absh <= hmin
                    cheb_warn("MATLAB:ode113:IntegrationTolNotMet",
                        "Failure at t=$(tlast).  Unable to meet integration tolerances " *
                        "without reducing the step size below the smallest value " *
                        "allowed ($(hmin)) at time t.")
                    t = tlast
                    stats = MStruct(nsteps = nsteps, nfailed = nfailed, nfevals = a.nfe[])
                    idata = _ode113_idata(phi3d, psi2d, klastvec, tstepv, ystepv, idxNN, neq, T)
                    return _ode_finish(a, out, ev, stats, idata, nargout)
                end
                # restore t, phi, psi
                phase1 = false
                t = tlast
                for i in 1:k
                    @views phi[:, i] .= (phi[:, i] .- phi[:, i+1]) ./ beta[i]
                end
                for i in 2:k
                    psi[i-1] = psi[i] - h
                end
                failed += 1
                reduce = 0.5
                if failed == 3
                    knew = 1
                elseif failed > 3
                    reduce = min(0.5, sqrt(0.5 * rtol / erk))
                end
                absh = max(reduce * absh, hmin)
                h = tdir * absh
                k = knew
                done = false
            else
                break
            end
        end
        nsteps += 1
        klast = k
        hlast = h

        # correct and evaluate
        ynew = p .+ (h * g[k+1]) .* phikp1
        if nonNegative
            for i in idxNN
                real(ynew[i]) < 0 && (ynew[i] = 0)
            end
        end
        yp = fcn(t, ynew)
        # update differences
        @views phi[:, k+1] .= yp .- phi[:, 1]
        @views phi[:, k+2] .= phi[:, k+1] .- phi[:, k+2]
        for i in 1:k
            @views phi[:, i] .+= phi[:, k+1]
        end
        if knew == k - 1 || k == maxk
            phase1 = false
        end
        # select a new order
        kold = k
        if phase1
            k += 1
        elseif knew == k - 1
            k -= 1
            erk = erkm1
        elseif k + 1 <= ns
            if normcontrol
                erkp1 = absh * gstar[k+1] * (norm(phi[:, k+2]) * invwt[1])
            else
                erkp1 = absh * gstar[k+1] * _ode_infnormw(phi[:, k+2], 1 ./ invwt)
            end
            if k == 1
                if erkp1 < 0.5 * erk
                    k += 1
                    erk = erkp1
                end
            else
                if erkm1 <= min(erk, erkp1)
                    k -= 1
                    erk = erkm1
                elseif k < maxk && erkp1 < erk
                    k += 1
                    erk = erkp1
                end
            end
        end

        # store data for interpolation (at the end of the step)
        tstep = t
        phistep = copy(phi)
        psistep = copy(psi)
        kl = klast
        ntrp = tt -> _ode113_ntrp(tt, tstep, ynew, kl, phistep, psistep, idxNN)[1]
        push!(phi3d, phistep); push!(psi2d, psistep); push!(klastvec, klast)
        push!(tstepv, tstep); push!(ystepv, copy(ynew))

        stop = false
        tout_new = t
        yout_new = ynew
        if ev !== nothing
            te, ye, ie, vnew, stop = _ode_zero(ntrp, ev, tlast, y, t, ynew, t0)
            append!(ev.te, te); append!(ev.ye, ye); append!(ev.ie, ie)
            ev.v = vnew
            if stop
                tout_new = te[end]
                yout_new = ye[end]
                done = true
            end
        end
        outstop = _ode_output_step!(out, ntrp, tlast, tout_new, yout_new, stop)
        outstop && (done = true)
        done && break

        # select a new step size
        if phase1
            absh = 2 * absh
        elseif 0.5 * rtol >= erk * two[k+1]
            absh = 2 * absh
        elseif 0.5 * rtol < erk
            reduce = (0.5 * rtol / erk)^(1 / (k + 1))
            absh = absh * max(0.5, min(0.9, reduce))
        end
        h = tdir * absh
        y = ynew
    end
    stats = MStruct(nsteps = nsteps, nfailed = nfailed, nfevals = a.nfe[], tfinal = tfinal)
    idata = _ode113_idata(phi3d, psi2d, klastvec, tstepv, ystepv, idxNN, neq, T)
    return _ode_finish(a, out, ev, stats, idata, nargout)
end

function _ode113_idata(phi3d, psi2d, klastvec, tstepv, ystepv, idxNN, neq, T)
    n = length(phi3d)
    P = zeros(T, neq, 14, n)
    S = zeros(12, n)
    for k in 1:n
        P[:, :, k] = phi3d[k]
        S[:, k] = psi2d[k]
    end
    return MStruct(klastvec = reshape(copy(klastvec), 1, :), phi3d = P, psi2d = S,
                   tstep = copy(tstepv), ystep = _ode_ymat(T, ystepv, neq),
                   idxNonNegative = idxNN)
end

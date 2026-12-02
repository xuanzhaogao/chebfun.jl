# Port of the numerical path of @spinoperator/solvepde.m.
# Copyright 2017 by The University of Oxford and The Chebfun Developers.

"""
    solvepde(S::SpinOperator, N, dt[, pref]; nargout=1)

Solve the PDE described by `S` with `N` points per dimension and time
step `dt`. Called by `spin`, `spin2`, `spin3` and `spinsphere`. With
`nargout=2` return the solution and output times. With `nargout=3` also
return the elapsed time of the time-stepping loop. Plot preferences are
accepted and the numerical solve runs with plotting disabled.
"""
function solvepde(S::SpinOperator, N::Real, dt::Real, pref::SpinPreference = getPreference(S);
                  nargout::Int = 1)
    N = Int(N)
    dt = Float64(dt)
    N > 0 || cheb_error("SPINOPERATOR:solvepde", "The grid size must be positive.")
    isfinite(dt) && dt > 0 || cheb_error("SPINOPERATOR:solvepde", "The time step must be finite and positive.")
    dim = getDimension(S)
    diagonal = isDiag(S)
    tspan = S.tspan
    nVars = S.numVars
    u0 = _spinoperator_chebmatrix(S.init)
    length(tspan) >= 2 && all(isfinite, tspan) && all(>(0), diff(tspan)) ||
        cheb_error("SPINOPERATOR:solvepde", "TSPAN must contain at least two strictly increasing finite times.")
    nVars > 0 && length(u0.blocks) == nVars ||
        cheb_error("SPINOPERATOR:solvepde", "Supply an initial condition for each unknown function.")
    dom = u0[1].domain
    tf = last(tspan)
    if S.domain != vec(collect(dom))
        cheb_error("SPINOPERATOR:solvepde", "The initial condition and the operator do not live on the same domain.")
    end

    L, Nc = discretize(S, N)
    Nv = S.nonlinearPartVals
    schemeName = pref.scheme
    if !diagonal && _isemptyval(schemeName)
        schemeName = isreal(L) ? "imexbdf4" : "lirk4"
    end
    K = _spinoperator_scheme(schemeName)
    q = K.steps
    if diagonal
        K isa ExpInteg || cheb_error("SPINOPERATOR:solvepde", "Use exponential integrators with SPIN/SPIN2/SPIN3. See EXPINTEG.")
    else
        K isa Imex || cheb_error("SPINOPERATOR:solvepde", "Use IMEX schemes with SPINSPHERE. See IMEX.")
    end
    M = K isa ExpInteg ? pref.M : nothing

    compGrid = getGrid(S, N, dom)
    v2c = getVals2CoeffsTransform(S)
    c2v = getCoeffs2ValsTransform(S)
    # Values use blocks of N rows. Coefficients on the sphere use blocks
    # of N^2 entries, holding each variable's doubled-up Fourier grid.
    nCoeffs = diagonal ? N : N^2
    if diagonal
        vInit = vcat((feval(u0[k], compGrid...) for k in 1:nVars)...)
        cInit = _spinoperator_transform(v2c, vInit, N, nVars)
    else
        cInit = vcat((vec(coeffs2(u0[k], N, N)) for k in 1:nVars)...)
        vInit = _spinoperator_transform(c2v, cInit, nCoeffs, nVars)
    end
    coeffs = _spinoperator_transform(v2c, Nv(vInit), N, nVars)
    NcInit = diagonal ? Nc .* coeffs : Nc * coeffs
    cOld, NcOld = [cInit], [NcInit]
    if q > 1
        cOld, NcOld = startMultistep(K, dt, L, Nc, Nv, pref, S, cOld, NcOld)
    end

    schemeCoeffs = computeCoeffs(K, dt, L, M, S)
    ind = vec(getDealiasingIndexes(S, N, nVars))
    dealias = lowercase(String(pref.dealias)) == "on"
    vOut = AbstractArray[vInit]
    tOut = [0.0]

    start = time_ns()
    iter = 0
    t = (q-1)*dt
    pos = 2
    while t < tf
        cNew, NcNew = oneStep(K, dt, schemeCoeffs, Nc, Nv, nVars, S, cOld, NcOld)
        if any(isnan, cNew[1])
            cheb_error("SPINOPERATOR:solvepde", "The solution blew up. Try a smaller time-step.")
        end
        iter += 1
        t = (iter+q-1)*dt
        cOld, NcOld = cNew, NcNew

        if abs(t - tspan[pos]) < 1e-10
            # MATLAB assigns the history before dealiasing the output.
            coeffs = cNew[1]
            if dealias
                coeffs = copy(coeffs)
                coeffs[ind] .= 0
            end
            v = _spinoperator_transform(_spinoperator_outputTransform(c2v), coeffs, nCoeffs, nVars)
            push!(vOut, v)
            push!(tOut, t)
            pos += 1
            pos > length(tspan) && break
        end
    end
    computingTime = (time_ns() - start)*1e-9

    fun = getChebfunType(S)
    # Convert the MESHGRID layout to CHEBFUN3's NDGRID layout.
    if dim == 3
        for l in eachindex(vOut)
            vOut[l] = _spinoperator_transform(v -> permutedims(v, (2, 1, 3)), vOut[l], N, nVars)
        end
    end
    vOut = reshapeData(S, vOut, nVars)

    if length(tspan) == 2 && nVars == 1
        uOut = fun(last(vOut), dom, "trig")
    else
        rows = size(first(vOut), 1) ÷ nVars
        data = length(tspan) == 2 ? vOut[end:end] : vOut
        uOut = chebmatrix(Any[fun(_spinoperator_block(v, rows, k), dom, "trig")
                              for k in 1:nVars, v in data], dom)
    end
    nargout == 1 && return uOut
    nargout == 2 && return (uOut, tOut)
    return (uOut, length(tspan) == 2 ? tOut[2] : tOut, computingTime)
end

function _spinoperator_outputTransform(c2v)
    return function (c)
        vals = c2v(c)
        if maximum(abs ∘ imag, vals) < maximum(abs, vals)*1e-10
            vals = real(vals)
        end
        return vals
    end
end

function _spinoperator_scheme(name)
    if name isa Union{AbstractString,Symbol}
        for constructor in (expinteg, imex)
            try
                return constructor(name)
            catch err
                err isa ChebfunError || rethrow()
            end
        end
    end
    cheb_error("SPINOPERATOR:solvepde", "Unrecognized time-stepping scheme. See EXPINTEG and IMEX for available schemes.")
end

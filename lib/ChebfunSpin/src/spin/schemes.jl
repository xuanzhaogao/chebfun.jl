# Ports of @expinteg/{expinteg,phiFun,phiEval,psiEval,gammaFun,gammaEval,oneStep,
# startMultistep}.m and @imex/{imex,computeCoeffs,oneStep,startMultistep}.m.
# Copyright 2017 by The University of Oxford and The Chebfun Developers.

const _expinteg_schemes = (
    abnorsett4 = (4, 1, 4),
    abnorsett5 = (5, 1, 5),
    abnorsett6 = (6, 1, 6),
    etdrk2 = (2, 2, 1),
    etdrk4 = (4, 4, 1),
    exprk5s8 = (5, 8, 1),
    friedli = (4, 4, 1),
    var"hochbruck-ostermann" = (4, 5, 1),
    krogstad = (4, 4, 1),
    minchev = (4, 4, 1),
    var"strehmel-weiner" = (4, 4, 1),
    ablawson4 = (4, 1, 4),
    lawson4 = (4, 4, 1),
    genlawson41 = (4, 4, 1),
    genlawson42 = (4, 4, 2),
    genlawson43 = (4, 4, 3),
    genlawson44 = (5, 4, 4),
    genlawson45 = (6, 4, 5),
    modgenlawson41 = (4, 4, 1),
    modgenlawson42 = (4, 4, 2),
    modgenlawson43 = (4, 4, 3),
    modgenlawson44 = (5, 4, 4),
    modgenlawson45 = (6, 4, 5),
    pec423 = (4, 2, 3),
    pecec433 = (4, 3, 3),
    pec524 = (5, 2, 4),
    pecec534 = (5, 3, 4),
    pec625 = (6, 2, 5),
    pecec635 = (6, 3, 5),
    pec726 = (7, 2, 6),
    pecec736 = (7, 3, 6),
)

"""
    expinteg(scheme)

Construct the named exponential integrator for time stepping in `spin`,
`spin2`, and `spin3`. Scheme names are case insensitive.

- ETD Adams–Bashforth: `abnorsett4`, `abnorsett5`, `abnorsett6`.
- ETD Runge–Kutta: `etdrk2`, `etdrk4`, `exprk5s8`, `friedli`,
  `hochbruck-ostermann`, `krogstad`, `minchev`, `strehmel-weiner`.
- Lawson: `lawson4`, `ablawson4`.
- Generalized Lawson: `genlawson41` through `genlawson45`.
- Modified generalized Lawson: `modgenlawson41` through `modgenlawson45`.
- Predictor-corrector: `pec423`, `pecec433`, `pec524`, `pecec534`,
  `pec625`, `pecec635`, `pec726`, `pecec736`.
"""
function expinteg(scheme::Union{AbstractString,Symbol})
    name = Symbol(lowercase(String(scheme)))
    hasproperty(_expinteg_schemes, name) ||
        cheb_error("EXPINTEG:constructor", "Unrecognized scheme.")
    order, stages, steps = getproperty(_expinteg_schemes, name)
    return ExpInteg(stages, order, String(scheme), steps)
end

expinteg() = ExpInteg(0, 0, "", 0)

"""
    imex(scheme)

Construct an implicit-explicit integrator for time stepping in `spinsphere`.
The case-insensitive scheme names are `imexbdf4` for diffusive PDEs and
`lirk4` for diffusive or dispersive PDEs.
"""
function imex(scheme::Union{AbstractString,Symbol})
    name = lowercase(String(scheme))
    name == "imexbdf4" && return Imex(1, 4, String(scheme), 4)
    name == "lirk4" && return Imex(5, 4, String(scheme), 1)
    cheb_error("IMEX:constructor", "Unrecognized scheme.")
end

imex() = Imex(0, 0, "", 0)

"""
    expinteg_phiFun(l)

Return a function for evaluating the phi-function of index `l`, using
`phi₀(z) = exp(z)` and `phiₗ(z) = (phiₗ₋₁(z) - 1/(l-1)!)/z`.
See also [`expinteg_phiEval`](@ref).
"""
function expinteg_phiFun(l)
    l = Int(l)
    l >= 0 || throw(DomainError(l, "The phi-function index must be nonnegative."))
    phi = mexp
    fact = 1.0
    # MATLAB accumulates the factorial in double precision.
    for n in 1:l
        phi = let f = phi, coeff = 1 / fact
            z -> (f(z) .- coeff) ./ z
        end
        fact *= n
    end
    return phi
end

# Average over the quadrature nodes then restore the original spatial shape.
function _expinteg_contourMean(values, N, dim, nVars)
    avg = msum(values, 2) ./ size(values, 2)
    return reshape(avg, nVars*N, ntuple(_ -> N, dim - 1)...)
end

"""
    expinteg_phiEval(l, LR, N, dim, nVars)

Evaluate the phi-function of index `l` by contour integration on `LR`, with
`N` points in each spatial dimension and `nVars` unknowns.
"""
function expinteg_phiEval(l, LR, N, dim, nVars)
    phi = expinteg_phiFun(l)
    return _expinteg_contourMean(phi(LR), N, dim, nVars)
end

"""
    expinteg_psiEval(l, C, LR, N, dim, nVars)

Evaluate the psi-function of index `l`, scaled by `C`, by contour integration
on `LR`, with `N` points in each spatial dimension and `nVars` unknowns.
"""
function expinteg_psiEval(l, C, LR, N, dim, nVars)
    phi = expinteg_phiFun(l)
    return _expinteg_contourMean(C^l * phi(C * LR), N, dim, nVars)
end

function _expinteg_gammaScalar(j, k)
    j == 0 && return z -> (mexp(float(k)*z) - 1) / z
    g = z -> 0*z
    for m in 1:j
        gm = _expinteg_gammaScalar(j - m, k)
        g = let g = g, gm = gm, factor = (-1)^(m-1) / m
            z -> g(z) + factor * gm(z)
        end
    end
    if j <= k
        return let g = g, coeff = Float64(binomial(BigInt(k), j))
            z -> (g(z) - coeff) / z
        end
    end
    return let g = g
        z -> g(z) / z
    end
end

"""
    expinteg_gammaFun(j, k)

Return a function for evaluating gamma-function `(j, k)` recursively.
See also [`expinteg_gammaEval`](@ref).
"""
function expinteg_gammaFun(j, k)
    g = _expinteg_gammaScalar(Int(j), k)
    return z -> g.(z)
end

"""
    expinteg_gammaEval(j, k, LR, N, dim, nVars)

Evaluate gamma-function `(j, k)` by contour integration on `LR`, with `N`
points in each spatial dimension and `nVars` unknowns.
"""
function expinteg_gammaEval(j, k, LR, N, dim, nVars)
    g = expinteg_gammaFun(j, k)
    return _expinteg_contourMean(g(LR), N, dim, nVars)
end

Base.@nospecializeinfer function _expinteg_nonlinear(coeffs, Nc, @nospecialize(Nv), N, nVars, v2c, c2v)
    vals = _spinoperator_transform(c2v, coeffs, N, nVars)
    vals = Nv(vals)
    return Nc .* _spinoperator_transform(v2c, vals, N, nVars)
end

function _spinscheme_updateHistory(sol, history, q)
    older = q == 1 ? history[2:end] : history[1:end-1]
    return [sol, older...]
end

"""
    uSol, NuSol = oneStep(K, dt, schemeCoeffs, Nc, Nv, nVars, S, uSol, NuSol)

Advance integrator `K` by `dt`, using the scheme coefficients and the
nonlinear parts `Nc` (coefficient space) and `Nv` (value space) for spin
operator `S` with `nVars` unknowns. Return the updated solution and nonlinear
histories with the newest step first.
"""
Base.@nospecializeinfer function oneStep(K::ExpInteg, _, schemeCoeffs, Nc, @nospecialize(Nv), nVars, S, uSol, NuSol)
    s = K.stages
    q = K.steps
    N = size(uSol[1], 1) ÷ nVars

    v2c = getVals2CoeffsTransform(S)
    c2v = getCoeffs2ValsTransform(S)
    A, B, E, U, V = schemeCoeffs.A, schemeCoeffs.B, schemeCoeffs.E,
                    schemeCoeffs.U, schemeCoeffs.V

    vSol = Vector{Any}(undef, s)
    NvSol = Vector{Any}(undef, s)
    vSol[1] = uSol[1]
    NvSol[1] = NuSol[1]

    # Internal stages.
    for i in 2:s
        vSol[i] = E[i] .* vSol[1]
        for j in 1:i-1
            if A[i, j] !== nothing
                vSol[i] = vSol[i] + A[i, j] .* NvSol[j]
            end
        end
        for j in 1:q-1
            if U[i, j] !== nothing
                vSol[i] = vSol[i] + U[i, j] .* NuSol[j+1]
            end
        end
        NvSol[i] = _expinteg_nonlinear(vSol[i], Nc, Nv, N, nVars, v2c, c2v)
    end

    # Final update from the stages and the previous steps.
    sol = E[s+1] .* vSol[1]
    for i in 1:s
        if B[i] !== nothing
            sol = sol + B[i] .* NvSol[i]
        end
    end
    for i in 1:q-1
        if V[i] !== nothing
            sol = sol + V[i] .* NuSol[i+1]
        end
    end

    Nsol = _expinteg_nonlinear(sol, Nc, Nv, N, nVars, v2c, c2v)
    return _spinscheme_updateHistory(sol, uSol, q),
           _spinscheme_updateHistory(Nsol, NuSol, q)
end

"""
    uSol, NuSol = startMultistep(K, dt, L, Nc, Nv, pref, S, uInit, NuInit)

Build the start-up history of integrator `K` from initial Fourier
coefficients and nonlinear evaluations. Exponential integrators use ETDRK2
followed by fixed-point refinement, and IMEX integrators use LIRK4.
"""
Base.@nospecializeinfer function startMultistep(K::ExpInteg, dt, L, Nc, @nospecialize(Nv), pref, S, uInit, NuInit)
    M = pref.M
    q = K.steps
    errTol = min(1e-2, max(1e-10, dt^q))
    nVars = S.numVars
    N = size(L, 1) ÷ nVars
    dim = getDimension(S)

    v2c = getVals2CoeffsTransform(S)
    c2v = getCoeffs2ValsTransform(S)

    uSol = Vector{Any}(undef, q)
    NuSol = Vector{Any}(undef, q)
    uSol[q] = uInit[1]
    NuSol[q] = NuInit[1]

    # Part 1: obtain an initial approximation with ETDRK2.
    starter = expinteg("etdrk2")
    schemeCoeffs = computeCoeffs(starter, dt, L, M, S)
    uOld, NuOld = uInit, NuInit
    for j in 1:q-1
        uOld, NuOld = oneStep(starter, nothing, schemeCoeffs, Nc, Nv, nVars,
                              S, uOld, NuOld)
        uSol[q-j] = uOld[1]
        NuSol[q-j] = NuOld[1]
    end

    # Part 2: refine the history by fixed-point iteration.
    LR = computeLR(S, dt, L, M)
    g = Matrix{Any}(undef, q-1, q-1)
    g0 = Vector{Any}(undef, q-1)
    for j in 1:q-1
        g0[j] = expinteg_gammaEval(0, j, LR, N, dim, nVars)
        for k in 1:q-1
            g[j, k] = expinteg_gammaEval(j, k, LR, N, dim, nVars)
        end
    end
    if isreal(L)
        g = map(real, g)
        g0 = map(real, g0)
    end

    err = 1.0
    uOld, NuOld = uSol, NuSol
    iter = 0
    maxIter = 100
    while err > errTol && iter < maxIter
        iter += 1
        err = 0.0
        uNew, NuNew = similar(uOld), similar(NuOld)
        for j in 1:q-1
            uNew[q-j] = mexp((j*dt)*L) .* uOld[q] + dt*g0[j] .* NuOld[q]
            for l in 1:q-1
                temp = 0
                for i in 0:l
                    temp = temp .+ ((-1)^i * binomial(l, i)) .* NuOld[q-l+i]
                end
                uNew[q-j] = uNew[q-j] + dt*g[l, j] .* temp
            end
            temp = abs.(uOld[q-j] - uNew[q-j])
            err = mmax(err, mmaximum(vec(temp)))
            NuNew[q-j] = _expinteg_nonlinear(uNew[q-j], Nc, Nv, N, nVars, v2c, c2v)
        end
        uNew[q] = uOld[q]
        NuNew[q] = NuOld[q]
        uOld, NuOld = uNew, NuNew
    end

    if iter >= maxIter
        cheb_warn("CHEBFUN:EXPINTEG:startMultistep:convergence",
                  "Fixed-point iteration might not have converged.")
    end
    if any(isnan, uOld[1])
        cheb_error("CHEBFUN:EXPINTEG:startMultistep:diverged",
                   "Fixed-point iteration diverged. Try a smaller time-step.")
    end
    return uOld, NuOld
end

"""
    computeCoeffs(K::Imex, dt, Lap, M, S)

Compute the sparse LU factorizations for the IMEX scheme `K` on the sphere,
using the discretized linear part `Lap` and a multiplication-by-sin²
preconditioner. The contour quadrature argument `M` is unused by IMEX.
"""
function computeCoeffs(K::Imex, dt, Lap, _, S)
    nVars = S.numVars
    N = isqrt(size(Lap, 1) ÷ nVars)

    S isa SpinOpSphere ||
        cheb_error("IMEX:computeCoeffs", "IMEX schemes require a spinopsphere.")
    Tsin2, _, _ = _spinopsphere_sinSquared(N)
    Tsin2 = kron(sparse(1.0I, N, N), Tsin2)
    precond = kron(sparse(1.0I, nVars, nVars), Tsin2)

    scheme = lowercase(K.scheme)
    if scheme == "lirk4"
        lufactors = (lu(precond), lu(precond - (1/4*dt)*Lap))
    elseif scheme == "imexbdf4"
        lufactors = (lu(25*precond - (12*dt)*Lap),)
    else
        cheb_error("IMEX:computeCoeffs", "Unrecognized scheme.")
    end
    return MStruct(precond = precond, linmat = Lap, lufactors = lufactors)
end

Base.@nospecializeinfer function oneStep(K::Imex, dt, schemeCoeffs, gc, @nospecialize(gv), nVars, S, uSol, NuSol)
    q = K.steps
    N = isqrt(size(uSol[1], 1) ÷ nVars)

    v2c = getVals2CoeffsTransform(S)
    c2v = getCoeffs2ValsTransform(S)
    function nonlinear(coeffs)
        vals = _spinoperator_transform(c2v, coeffs, N^2, nVars)
        return gc * _spinoperator_transform(v2c, gv(vals), N, nVars)
    end

    v = uSol[1]
    Nv = NuSol[1]
    P = schemeCoeffs.precond
    Lap = schemeCoeffs.linmat
    scheme = lowercase(K.scheme)
    if scheme == "lirk4"
        F, Fa = schemeCoeffs.lufactors
        w = P*v
        wa = w + dt*P*1/4*Nv
        a = Fa \ wa
        Na = nonlinear(a)
        wb = w + dt*Lap*1/2*a + dt*P*(-1/4*Nv + Na)
        b = Fa \ wb
        Nb = nonlinear(b)
        wc = w + dt*Lap*(17/50*a - 1/25*b) + dt*P*(-13/100*Nv + 43/75*Na + 8/75*Nb)
        c = Fa \ wc
        Nc = nonlinear(c)
        wd = w + dt*Lap*(371/1360*a - 137/2720*b + 15/544*c) +
             dt*P*(-6/85*Nv + 42/85*Na + 179/1360*Nb - 15/272*Nc)
        d = Fa \ wd
        Nd = nonlinear(d)
        we = w + dt*Lap*(25/24*a - 49/48*b + 125/16*c - 85/12*d) +
             dt*P*(79/24*Na - 5/8*Nb + 25/2*Nc - 85/6*Nd)
        e = Fa \ we
        Ne = nonlinear(e)
        v = v + dt*(F \ (Lap*(25/24*a - 49/48*b + 125/16*c - 85/12*d + 1/4*e))) +
            dt*(25/24*Na - 49/48*Nb + 125/16*Nc - 85/12*Nd + 1/4*Ne)
    elseif scheme == "imexbdf4"
        F = only(schemeCoeffs.lufactors)
        v = F \ (P*(48*uSol[1] - 36*uSol[2] + 16*uSol[3] - 3*uSol[4] +
                    48*dt*NuSol[1] - 72*dt*NuSol[2] + 48*dt*NuSol[3] - 12*dt*NuSol[4]))
    end

    Nv = nonlinear(v)
    return _spinscheme_updateHistory(v, uSol, q),
           _spinscheme_updateHistory(Nv, NuSol, q)
end

Base.@nospecializeinfer function startMultistep(K::Imex, dt, L, Nc, @nospecialize(Nv), _, S, uInit, NuInit)
    q = K.steps
    nVars = S.numVars

    uSol = Vector{Any}(undef, q)
    NuSol = Vector{Any}(undef, q)
    uSol[q] = uInit[1]
    NuSol[q] = NuInit[1]

    # Start the multistep scheme with one-step LIRK4.
    starter = imex("lirk4")
    schemeCoeffs = computeCoeffs(starter, dt, L, nothing, S)
    uOld, NuOld = uInit, NuInit
    for j in 1:q-1
        uOld, NuOld = oneStep(starter, dt, schemeCoeffs, Nc, Nv, nVars, S, uOld, NuOld)
        uSol[q-j] = uOld[1]
        NuSol[q-j] = NuOld[1]
    end
    return uSol, NuSol
end

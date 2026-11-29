# Port of diffmat.m, diffrow.m, cumsummat.m, intmat.m, introw.m.

"""
    D = diffmat(N)
    D = diffmat(N, p)
    D = diffmat(N, p, dom)
    D = diffmat([m n], p, dom)               (rectangular, m x n)
    D = diffmat(N, p, dom, "rect")           (m = N - p)
    D = diffmat(N, p, dom, "periodic")       (Fourier; also "trig")
    D = diffmat(N, p, dom, mapFrom, mapTo)   ("chebkind1", "chebkind2", "leg")
    D = diffmat(N, p, dom, ..., lbc, rbc)    ("dirichlet", "neumann", "sum",
                                              or vectors of them; `nothing`/[]
                                              for none)

Port of diffmat.m: differentiation matrices for Chebyshev (1st/2nd kind),
Legendre and Fourier grids, rectangular differentiation matrices and
boundary-bordered matrices.  Arguments may be given in any order as in
MATLAB.
"""
function diffmat(N, varargin...)
    m, n, p, dom, bc, nlbc, nrbc, mapFrom, mapTo = _diffmat_parseInputs(N, varargin...)

    if lowercase(mapFrom) == lowercase(mapTo) && m == n    # Square case:
        if lowercase(mapFrom) == "chebkind1"
            D = chebcolloc1_diffmat(n, p)
        elseif lowercase(mapFrom) == "chebkind2"
            D = chebcolloc2_diffmat(n, p)
        elseif lowercase(mapFrom) == "periodic"
            D = trigcolloc_diffmat(n, p)
        else
            # Legendre: Map to Chebyshev, differentiate, map back.
            x, _, v = legpts(n; nargout = 3)
            y, _, w = chebpts(n; nargout = 3)
            z = legpts(n)
            P1 = barymat(y, x, v)
            P2 = barymat(z, y, w)
            D = chebcolloc2_diffmat(n, p)
            D = P2 * D * P1
            # Flipping trick:
            d = [D[i, n+1-i] for i in 1:n]          # diag(rot90(D))
            d = sign.(d) .* (abs.(d) .+ abs.(reverse(d))) ./ 2
            for j in 1:n                            # D(logical(flipud(eye(N)))) = d
                D[n+1-j, j] = d[j]
            end
            DRot = rot180(D)
            for j in 1:n, i in 1:n                  # idxTo = rot90(~triu(ones(N)))
                if i + j > n + 1
                    D[i, j] = (-1)^p * DRot[i, j]
                end
            end
            if isodd(n)
                D[div(n + 1, 2), div(n + 1, 2)] = 0
            end
        end
    elseif lowercase(mapTo) == "chebkind1"
        if lowercase(mapFrom) == "chebkind1"
            D = p == 1 ? _diffmat_rectdiff1(m, n) : _diffmat_rectdiff_rec(m, n, p, 1)
        elseif lowercase(mapFrom) == "chebkind2"
            D = p == 1 ? _diffmat_rectdiff2(m, n) : _diffmat_rectdiff_rec(m, n, p, 2)
        else
            x, _, v = legpts(n; nargout = 3)
            y, _, w = chebpts(n; nargout = 3)
            z = chebpts(m, 1)
            P1 = barymat(y, x, v)
            P2 = barymat(z, y, w)
            D = chebcolloc2_diffmat(n, p)
            D = P2 * D * P1
        end
    elseif lowercase(mapTo) == "chebkind2"
        z, _, _, s = chebpts(m; nargout = 4)
        if lowercase(mapFrom) == "chebkind1"
            D = chebcolloc1_diffmat(n, p)
            x, _, v, r = chebpts(n, 1; nargout = 4)
            P = barymat(z, x, v, s, r, true)
            D = P * D
        elseif lowercase(mapFrom) == "chebkind2"
            D = chebcolloc2_diffmat(n, p)
            x, _, v, r = chebpts(n; nargout = 4)
            P = barymat(z, x, v, s, r, true)
            D = P * D
        else
            x, _, v = legpts(n; nargout = 3)
            y, _, w = chebpts(n; nargout = 3)
            P1 = barymat(y, x, v)
            P2 = barymat(z, y, w)
            D = chebcolloc2_diffmat(n, p)
            D = P2 * D * P1
        end
    elseif lowercase(mapTo) == "leg"
        z = legpts(m)
        if lowercase(mapFrom) == "chebkind1"
            D = chebcolloc1_diffmat(n, p)
            x, _, v = chebpts(n, 1; nargout = 3)
            P = barymat(z, x, v)
            D = P * D
        elseif lowercase(mapFrom) == "chebkind2"
            D = chebcolloc2_diffmat(n, p)
            x, _, v = chebpts(n; nargout = 3)
            P = barymat(z, x, v)
            D = P * D
        else
            x, _, v = legpts(n; nargout = 3)
            y, _, w = chebpts(n; nargout = 3)
            P1 = barymat(y, x, v)
            P2 = barymat(z, y, w)
            D = chebcolloc2_diffmat(n, p)
            D = P2 * D * P1
        end
    end

    # Scale:
    scl = (2 / (dom[end] - dom[1]))^p
    D = scl .* D

    # Boundary conditions:
    if !isempty(bc)
        nbc = nlbc + nrbc
        BC = zeros(nbc, n)
        for j in 1:nbc
            if j <= nlbc
                z = -1.0; r = pi; idx = 1
            else
                z = 1.0; r = 0.0; idx = n
            end
            bcj = bc[j]
            if bcj == "dirichlet"
                if lowercase(mapFrom) == "chebkind1"
                    x, _, v, t = chebpts(n, 1; nargout = 4)
                    BC[j, :] = barymat(z, x, v, r, t)
                elseif lowercase(mapFrom) == "chebkind2"
                    Im = eye(n)
                    BC[j, :] = Im[idx, :]
                else
                    x, _, v = legpts(n; nargout = 3)
                    BC[j, :] = barymat(z, x, v)
                end
            elseif bcj == "neumann"
                if lowercase(mapFrom) == "chebkind1"
                    DD = diffmat(n, 1, dom, "chebkind1")
                    x, _, v, t = chebpts(n, 1; nargout = 4)
                    P = barymat(z, x, v, r, t)
                    DD = P * DD
                    BC[j, :] = DD
                elseif lowercase(mapFrom) == "chebkind2"
                    DD = diffmat(n, 1, dom)
                    BC[j, :] = DD[idx, :]
                else
                    DD = diffmat(n, 1, dom)
                    x, _, v = legpts(n; nargout = 3)
                    y = chebpts(n)
                    P = barymat(y, x, v)
                    DD = DD * P
                    BC[j, :] = DD[idx, :]
                end
            elseif bcj == "sum"
                if lowercase(mapFrom) == "chebkind1"
                    _, w = chebpts(n, dom, 1; nargout = 2)
                elseif lowercase(mapFrom) == "chebkind2"
                    _, w = chebpts(n, dom; nargout = 2)
                else
                    _, w = legpts(n, dom; nargout = 2)
                end
                BC[j, :] = w
            else
                cheb_error("CHEBFUN:diffmat:wrongBC", "Unknown type of boundary conditions.")
            end
        end
    end

    # Append or replace rows with boundary conditions:
    if !isempty(bc) && m == n
        D[1:nlbc, :] = BC[1:nlbc, :]
        D[end-nrbc+1:end, :] = BC[nlbc+1:end, :]
    elseif !isempty(bc)
        D = [BC[1:nlbc, :]; D; BC[nlbc+1:end, :]]
    end
    return D
end

# min(abs(denom), [], 2) column index per row, as linear indices.
function _diffmat_minidx(denom)
    m = size(denom, 1)
    return [CartesianIndex(i, mfindmin(abs.(denom[i, :]))[2]) for i in 1:m]
end

# D(idx) = 0; D(idx) = -sum(D, 2);
function _diffmat_negsum!(D, idx)
    for c in idx
        D[c] = 0
    end
    s = sum(D; dims = 2)
    for (i, c) in enumerate(idx)
        D[c] = -s[i]
    end
    return D
end

# ii = logical(rot90(tril(ones(m, n)), 2)): ii(i,j) <=> j - i >= n - m
_diffmat_rotidx(m, n) = [j - i >= n - m for i in 1:m, j in 1:n]

function _diffmat_rectdiff1(m, n)
    # Explicit construction of rectangular differentiation matrix (1st kind).
    T = angles(ChebTech1, n)            # (row)
    c = n - m
    TAU = angles(ChebTech1, m)          # (column)
    denom = [2 * sin((TAU[i] + T[j]) / 2) * sin((TAU[i] - T[j]) / 2) for i in 1:m, j in 1:n]
    sgn = ones(m, n)
    if isodd(c)
        sgn[1:2:end, 2:2:end] .= -1
        sgn[2:2:end, 1:2:end] .= -1
    else
        sgn[1:2:end, 1:2:end] .= -1
        sgn[2:2:end, 2:2:end] .= -1
    end
    A = (cos.(c .* TAU) ./ sin.(TAU)) * transpose(sin.(T))
    B = (sin.(c .* TAU) ./ n) * transpose(sin.(T))
    D = sgn .* (A .- B ./ denom) ./ denom
    idx = _diffmat_minidx(denom)
    _diffmat_negsum!(D, idx)
    if c == 1
        ii = _diffmat_rotidx(m, n)
        rot90D = rot180(D)
        D[ii] = -rot90D[ii]
    end
    return D
end

function _diffmat_rectdiff2(m, n)
    # Explicit construction of rectangular differentiation matrix (2nd kind).
    nm1 = n - 1
    cm1 = nm1 - m
    t = chebpts(n)                      # Second-kind grid (row).
    tau = chebpts(m, 1)                 # First-kind grid.
    T = angles(ChebTech2, n)            # Second-kind grid (angles).
    TAU = angles(ChebTech1, m)          # First-kind grid (angles).
    denom = [2 * sin((TAU[i] + T[j]) / 2) * sin((TAU[i] - T[j]) / 2) for i in 1:m, j in 1:n]
    numer = (1 .- tau * transpose(t)) .* (cos.(cm1 .* TAU) ./ sin.(TAU))
    sgn = (-1)^cm1
    if cm1 == 0
        D = numer ./ denom .^ 2 ./ nm1
    else
        D = repeat(sin.(cm1 .* TAU), 1, n) ./ denom .+ numer ./ denom .^ 2 ./ nm1
        D = sgn .* D
    end
    D[:, [1, n]] = 0.5 .* D[:, [1, n]]     # Scaling for first and last columns.
    if cm1 == 0
        ii = _diffmat_rotidx(m, n)
        rot90D = rot180(D)
        D[ii] = sgn .* rot90D[ii]
    end
    D[1:2:end, 1:2:end] = -D[1:2:end, 1:2:end]
    D[2:2:end, 2:2:end] = -D[2:2:end, 2:2:end]
    idx = _diffmat_minidx(denom)
    _diffmat_negsum!(D, idx)
    if cm1 == 0
        D[1] = -0.25 / (nm1 * sin(pi / (2 * m)) * sin(pi / (4 * m))^2)
        D[end] = -D[1]
        D[1, 2] = -sum(D[1, [1; 3:n]])
        D[end, end-1] = -D[1, 2]
    end
    return D
end

function _diffmat_rectdiff_rec(m, n, p, kind)
    # Rectangular differentiation matrices of order p by recursion.
    sgn = ones(n)
    sgn[1:2:end] .= -1
    if kind == 1
        T = angles(ChebTech1, n)
        D = _diffmat_rectdiff1(m, n)
        a = [zeros(n); 1.0]
        sgn = (-1)^(n - 1) .* sgn .* sin.(T) ./ n
    else
        T = angles(ChebTech2, n)
        D = _diffmat_rectdiff2(m, n)
        a = [zeros(n - 2); -1.0; 0.0; 1.0]
        sgn = (-1)^(n - 1) .* sgn ./ (2 * (n - 1))
        sgn[[1, n]] = sgn[[1, n]] ./ 2
    end
    tau = chebpts(m, 1)
    TAU = angles(ChebTech1, m)
    a = _diffmat_computeDerCoeffs(a)
    denom = [2 * sin((TAU[i] + T[j]) / 2) * sin((TAU[i] - T[j]) / 2) for i in 1:m, j in 1:n]
    idx = _diffmat_minidx(denom)
    for l in 2:p
        a = _diffmat_computeDerCoeffs(a)
        Tt = clenshaw(tau, a)
        D = (Tt * transpose(sgn) .+ l .* D) ./ denom
    end
    _diffmat_negsum!(D, idx)
    return D
end

function _diffmat_computeDerCoeffs(c::AbstractVector)
    # Recurrence relation for coefficients of derivative.
    n = length(c)
    cout = zeros(n - 1)
    w = 2 .* collect(1:n-1)
    v = w .* c[2:end]
    cout[n-1:-2:1] = cumsum(v[n-1:-2:1])
    cout[n-2:-2:1] = cumsum(v[n-2:-2:1])
    cout[1] = 0.5 * cout[1]
    return cout
end

_isemptyarg(v) = v === nothing || (v isa AbstractArray && isempty(v))
_isbcname(v) = v isa Union{AbstractString,Symbol} && String(v) in ("dirichlet", "neumann", "sum")

function _diffmat_parseInputs(N, varargin...)
    p = 1
    dom = [-1.0, 1.0]
    mapFrom = ""
    mapTo = ""
    lbc = String[]
    nlbc = 0
    rbc = String[]
    nrbc = 0
    isLbcGiven = false
    isRbcGiven = false

    if N isa Number || length(N) == 1
        n = Int(N isa Number ? N : N[1])
        m = n
    elseif N[2] < 0
        n = Int(N[1])
        m = n + Int(N[2])
    else
        m = Int(N[1])
        n = Int(N[2])
    end

    for v in varargin
        if v === nothing || (v isa AbstractArray && isempty(v))
            if !isLbcGiven
                lbc = String[]
                isLbcGiven = true
            elseif !isRbcGiven
                rbc = String[]
                isRbcGiven = true
            end
        elseif v isa Number
            p = Int(v)
        elseif v isa AbstractArray{<:Number}
            dom = floatvec(v)
        elseif v isa Union{AbstractString,Symbol}
            s = String(v)
            if s == "rect"
                if lowercase(mapFrom) == "periodic"
                    cheb_error("CHEBFUN:diffmat:wrongInput",
                               "Rectangular Fourier differentiation matrices are not supported.")
                end
                if N isa Number || length(N) == 1
                    m = n - p
                end
            elseif s in ("periodic", "trig")
                mapFrom = "periodic"
                mapTo = "periodic"
                if m != n
                    cheb_error("CHEBFUN:diffmat:wrongInput",
                               "Rectangular Fourier differentiation matrices are not supported.")
                end
            elseif s in ("chebkind1", "chebkind2", "leg")
                if isempty(mapFrom)
                    mapFrom = s
                elseif isempty(mapTo)
                    mapTo = s
                else
                    cheb_error("CHEBFUN:diffmat:unknown", "Too many inputs for grid type.")
                end
            elseif s in ("dirichlet", "neumann", "sum")
                if !isLbcGiven
                    lbc = [s]
                    isLbcGiven = true
                elseif !isRbcGiven
                    rbc = [s]
                    isRbcGiven = true
                else
                    cheb_error("CHEBFUN:diffmat:unknown",
                               "Too many inputs for boundary condition. " *
                               "Use curly brackets to group left and right " *
                               "boundary conditions, if multiple boundary " *
                               "conditions are considered at one boundary.")
                end
            else
                cheb_error("CHEBFUN:diffmat:unknown", "Unknown input " * s)
            end
        elseif v isa Union{AbstractVector,Tuple}
            # A cell array of boundary conditions.
            if !isLbcGiven
                lbc = [String(b) for b in v]
                isLbcGiven = true
            elseif !isRbcGiven
                rbc = [String(b) for b in v]
                isRbcGiven = true
            else
                cheb_error("CHEBFUN:diffmat:unknown", "Unrecognized boundary condition.")
            end
        else
            cheb_error("CHEBFUN:diffmat:unknown", "Unknown input of type $(typeof(v)).")
        end
    end

    if !isempty(mapFrom) && isempty(mapTo)
        mapTo = mapFrom
    end
    if isempty(mapFrom)
        mapFrom = "chebkind2"
        mapTo = "chebkind2"
    end
    if p < 0
        cheb_error("CHEBFUN:diffmat:wrongInput",
                   "The order of differentiation matrix must be non-negative.")
    end
    if length(dom) > 2
        dom = dom[[1, end]]
        cheb_warn("CHEBFUN:diffmat:noBreaks", "DIFFMAT does not support domains with breakpoints.")
    end
    bc = [lbc; rbc]
    if !isempty(bc)
        nlbc = length(lbc)
        nrbc = length(rbc)
        if nlbc + nrbc != p
            cheb_error("CHEBFUN:diffmat:wrongBC",
                       "The number of boundary conditions must match differentiation order p.")
        end
    end
    return m, n, p, dom, bc, nlbc, nrbc, mapFrom, mapTo
end

"""
    r = diffrow(n, p, x, dom=[-1,1])           (Chebyshev grid)
    r = diffrow(n, p, x, dom, "trig")          (trigonometric grid)

Port of diffrow.m: the row of the `n`-point differentiation matrix of order
`p` corresponding to the endpoint `x` of `dom`.
"""
function diffrow(n::Integer, p::Integer, x::Real, dom = [-1.0, 1.0], type = nothing)
    dom = floatvec(dom)
    if type === nothing                   # Chebyshev grid
        D = diffmat([2, n], p, dom)
        if x == dom[1]
            return D[1, :]
        elseif x == dom[2]
            return D[end, :]
        else
            cheb_error("CHEBFUN:diffow", "illegal value of x")
        end
    else                                  # trigonometric grid
        D = diffmat([n, n], p, dom, "trig")
        if x == dom[1]
            return D[1, :]
        else
            cheb_error("CHEBFUN:diffow", "illegal value of x")
        end
    end
end

"""
    C = cumsummat(N)
    C = cumsummat(N, dom)
    C = cumsummat(N, disc)            (disc = "chebcolloc1", "chebcolloc2", ...)
    C = cumsummat(N, dom, disc)

Port of cumsummat.m: the N x N indefinite integration matrix for values at
the points of the discretization `disc` (default chebcolloc2, i.e. 2nd-kind
Chebyshev points) on `dom` (default `[-1, 1]`, MATLAB's
`cheboppref().domain`).  `disc` may be a string/symbol naming the
discretization; any other object `d` is used via `cumsummat(d, N)`.
"""
function cumsummat(N::Integer, dom = nothing, disc = nothing)
    if dom !== nothing && disc === nothing
        if dom isa Union{AbstractString,Symbol,Function,Type}
            disc = dom
            dom = [-1.0, 1.0]        # cheboppref().domain
        else
            disc = "chebcolloc2"
        end
    elseif dom === nothing
        disc = "chebcolloc2"
        dom = [-1.0, 1.0]            # cheboppref().domain
    end
    dom = floatvec(dom)
    if length(dom) > 2
        dom = dom[[1, end]]
        cheb_warn("CHEBFUN:cumsummat:noBreaks", "CUMSUMMAT does not support domains with breakpoints.")
    end
    scl = 0.5 * (dom[end] - dom[1])
    return scl .* _disc_cumsummat(disc, N)
end

function _disc_cumsummat(disc::Union{AbstractString,Symbol}, N)
    d = lowercase(String(disc))
    if d == "chebcolloc2"
        return chebcolloc2_cumsummat(N)
    elseif d == "chebcolloc1"
        return chebcolloc1_cumsummat(N)
    elseif d == "trigcolloc"
        return trigcolloc_cumsummat(N)
    end
    cheb_error("CHEBFUN:cumsummat:unknownDisc", "Unknown discretization " * String(disc) * ".")
end
_disc_cumsummat(disc, N) = cumsummat(disc, N)

"""
    K = intmat(N, p=1, dom=[-1,1])

Port of intmat.m: the p-fold integration matrix mapping values at N (or
N = [m, n]) Chebyshev points to values of the p-th indefinite integral at
m points.  Requires chebfun construction from a matrix of values and
`cumsum(f::ChebFun, p)`.
"""
function intmat(N, varargin...)
    p = 1
    dom = [-1.0, 1.0]
    if N isa Number || length(N) == 1
        n = Int(N isa Number ? N : N[1])
        m = n
    else
        m = Int(N[1])
        n = Int(N[2])
    end
    for v in varargin
        if v isa Number
            p = Int(v)
        elseif v isa AbstractArray{<:Number}
            dom = floatvec(v)
        else
            cheb_error("CHEBFUN:intmat:unknown", "Unknown input of type $(typeof(v)).")
        end
    end
    K = chebfun(eye(n), dom)
    K = cumsum(K, p)
    return feval(K, chebpts(m, dom))
end

"""
    r = introw(n, dom=[-1,1])

Port of introw.m: the Clenshaw-Curtis quadrature weights (row) on `n`
2nd-kind Chebyshev points (returned as a Vector).
"""
function introw(n::Integer, dom = [-1.0, 1.0])
    _, r = chebpts(n, dom; nargout = 2)
    return r
end

# Port of legpts.m (Gauss-Legendre points and weights).

"""
    x = legpts(n)
    x = legpts(n, interval)
    x = legpts(n, method)                 (method = "default", "GW", "ASY", "REC")
    x = legpts(n, interval, method)
    x, w, v, t = legpts(n, ...; nargout=4)

Port of legpts.m: the `n` Legendre points `x` (column Vector), Gauss-Legendre
weights `w` (a MATLAB row vector, returned as a Vector), barycentric weights
`v` and angles `t = acos(x)`.  Outputs beyond `x` are returned (as a tuple)
only when `nargout > 1`.  Methods: REC (recurrence + Newton, default for
n < 100), GW (Golub-Welsch), ASY (Hale-Townsend asymptotics, default for
n >= 100).
"""
function legpts(n::Real, int = nothing, meth = nothing; nargout::Int = 1)
    interval = [-1.0, 1.0]
    method = "default"
    method_set = meth !== nothing
    if int !== nothing
        if meth !== nothing
            interval = floatvec(int)
            method = String(meth)
        else
            if int isa AbstractString || int isa Symbol
                method = String(int)
                method_set = true
            else
                interval = floatvec(int)
            end
        end
        validStrings = ("default", "gw", "asy", "rec")
        if !(lowercase(method) in validStrings)
            if lowercase(method) == "glr"
                cheb_error("CHEBFUN:legpts:glr", "The GLR algorithm is no longer supported.")
            end
            cheb_error("CHEBFUN:legpts:inputs", "Unrecognised input string: " * method)
        end
        if length(interval) > 2
            cheb_warn("CHEBFUN:legpts:domain",
                      "Piecewise intervals are not supported and will be ignored.")
            interval = interval[[1, end]]
        end
    end

    if any(isinf, interval)
        cheb_error("CHEBFUN:legpts:interval", "Unbounded intervals are not supported.")
    end

    if n < 0
        cheb_error("CHEBFUN:legpts:nNegative", "First input should be a positive number.")
    elseif !(isfinite(n) && n == floor(n))
        cheb_error("CHEBFUN:legpts:nNonInteger", "First input should be an integer.")
    end
    n = Int(n)
    n == 0 && return _legpts_out(nargout, Float64[], Float64[], Float64[], Float64[])
    selector = method_set ? QuadratureOptions(method=Symbol(lowercase(method))).method : _QUAD_AUTO
    return _legpts_out(nargout, _legpts_rule(n, (interval[1], interval[2]), selector, nargout)...)
end

_legpts_out(nargout, x, w, v, t) = nargout <= 1 ? x : (x, w, v, t)[1:min(nargout, 4)]

function _legpts_rule(n::Int, interval::Tuple{T,T}, method::_QuadratureMethod,
                      nargout::Int, backend::Bool = true) where {T<:Number}
    if n == 0
        return T[], T[], Float64[], Float64[]
    elseif n == 1
        return [(interval[1] + interval[2]) / 2], [interval[2] - interval[1]], [1.0], [pi / 2]
    elseif n == 2
        x0 = [-1.0, 1.0] ./ sqrt(3)
        xm = (interval[2] - interval[1]) / 2 .* (x0 .+ 1) .+ interval[1]
        wm = [1.0, 1.0] .* (interval[2] - interval[1]) ./ 2
        return xm, wm, [1.0, -1.0], acos.(x0)
    end

    local x::Vector{Float64}, w::Vector{Float64}, v::Vector{Float64}, t::Vector{Float64}
    t = Float64[]
    # Auxiliary outputs need the port's accurate angles near the endpoints.
    if backend && method === _QUAD_AUTO && nargout < 3 && _legpts_backend_qualified(n)
        x, w = FastGaussQuadrature.gausslegendre(n)::Tuple{Vector{Float64},Vector{Float64}}
        v = Float64[]
    else
        if n <= 20 || (n < 100 && method === _QUAD_AUTO) || method === _QUAD_REC
            x, w, v = _legpts_rec(n)
        elseif method === _QUAD_GW
            x, w, v = _legpts_gw(n)
        else
            x, w, v, t = _legpts_asy(n, nargout)
        end
        if nargout > 2
            v = abs.(v)
            v ./= maximum(v)
            v[2:2:end] .= -v[2:2:end]
        end
        if nargout == 4 && isempty(t)
            t = acos.(x)
        end
    end

    if interval != _POINTS_INTERVAL
        dab = interval[2] - interval[1]
        if T === Float64
            x .= (x .+ 1) ./ 2 .* dab .+ interval[1]
            w .= dab .* w ./ 2
        else
            return (x .+ 1) ./ 2 .* dab .+ interval[1], dab .* w ./ 2, v, t
        end
    end
    return x, w, v, t
end

function _legpts_grid_rule(grid::LegendreGrid{R}, n::Integer, options::QuadratureOptions,
                           nargout::Int) where {R}
    d = grid.interval
    n = _point_grids_count(n)
    if R === Float64
        return _legpts_rule(n, d, options.method, nargout)
    end
    x, w, v, t = _legpts_rule(n, _POINTS_INTERVAL, options.method, nargout, false)
    scale = d[2] - d[1]
    xr = _point_grids_cast(R, x)
    wr = _point_grids_cast(R, w)
    if d != _POINTS_INTERVAL
        xr .= (xr .+ 1) ./ 2 .* scale .+ d[1]
        wr .= scale .* wr ./ 2
    end
    return xr, wr, _point_grids_cast(R, v), _point_grids_cast(R, t)
end

nodes(grid::LegendreGrid, n::Integer; options::QuadratureOptions = QuadratureOptions()) =
    _legpts_grid_rule(grid, n, options, 1)[1]

function quadrature(grid::LegendreGrid, n::Integer; options::QuadratureOptions = QuadratureOptions())
    x, w, _, _ = _legpts_grid_rule(grid, n, options, 2)
    return x, w
end

barycentric_weights(grid::LegendreGrid, n::Integer; options::QuadratureOptions = QuadratureOptions()) =
    _legpts_grid_rule(grid, n, options, 3)[3]

angles(grid::LegendreGrid, n::Integer; options::QuadratureOptions = QuadratureOptions()) =
    _legpts_grid_rule(grid, n, options, 4)[4]

function _legpts_gw(n)
    beta = 0.5 ./ sqrt.(1 .- (2 .* (1:n-1)) .^ (-2.0))   # 3-term recurrence coeffs
    T = SymTridiagonal(zeros(n), beta)                    # Jacobi matrix
    D, V = eigen(Matrix(T))                               # Eigenvalue decomposition
    x = D
    i = msortperm(x)
    x = x[i]
    w = 2 .* V[1, i] .^ 2
    v = sqrt.(1 .- x .^ 2) .* abs.(V[1, i])
    h = div(n, 2)
    ii = 1:h
    x = x[ii]
    w = w[ii]
    vmid = v[h+1]
    v = v[ii]
    if isodd(n)
        x = [x; 0.0; -x[end:-1:1]]
        w = [w; 2 - sum(2 .* w); w[end:-1:1]]
        v = [v; vmid; v[end:-1:1]]
    else
        x = [x; -x[end:-1:1]]
        w = [w; w[end:-1:1]]
        v = [v; v[end:-1:1]]
    end
    return x, w, v
end

function _legpts_rec(n)
    s = isodd(n) ? 1 : 0
    k = collect(div(n + s, 2):-1:1)
    theta = pi .* (4 .* k .- 1) ./ (4n + 2)
    nf = Float64(n)    # (MATLAB doubles: avoid Int overflow in n^4 for large n)
    x = (1 - (nf - 1) / (8 * nf^3) .- 1 / (384 * nf^4) .* (39 .- 28 ./ sin.(theta) .^ 2)) .* cos.(theta)
    Pm2 = ones(length(x))
    Pm1 = copy(x)
    PPm2 = zeros(length(x))
    PPm1 = ones(length(x))
    P = similar(x)
    PP = similar(x)
    dx = [Inf]
    counter = 0
    while norm(dx, Inf) > eps() && counter < 10
        counter += 1
        for k in 1:n-1
            P = ((2k + 1) .* Pm1 .* x .- k .* Pm2) ./ (k + 1)
            Pm2 = Pm1
            Pm1 = P
            PP = ((2k + 1) .* (Pm2 .+ x .* PPm1) .- k .* PPm2) ./ (k + 1)
            PPm2 = PPm1
            PPm1 = PP
        end
        dx = -P ./ PP
        x = x .+ dx
        Pm2 = ones(length(x))
        Pm1 = copy(x)
        PPm2 = zeros(length(x))
        PPm1 = ones(length(x))
    end
    for k in 1:n-1
        P = ((2k + 1) .* Pm1 .* x .- k .* Pm2) ./ (k + 1)
        Pm2 = Pm1
        Pm1 = P
        PP = ((2k + 1) .* (Pm2 .+ x .* PPm1) .- k .* PPm2) ./ (k + 1)
        PPm2 = PPm1
        PPm1 = PP
    end
    x = [-x[end:-1:1+s]; x]
    ders = [PP[end:-1:1+s]; PP]
    w = 2 ./ ((1 .- x .^ 2) .* ders .^ 2)
    v = 1 ./ ders
    return x, w, v
end

function _legpts_asy(n, nout)
    m = cld(n, 2)
    jk = besselroots(0, m)
    vn = 1 / (n + 0.5)
    a = jk .* vn
    u = cot.(a)
    ua = u .* a
    u2 = u .^ 2
    a2 = a .^ 2

    # Nodes:
    F0 = a
    F1 = 1 / 8 .* (u .* a .- 1) ./ a
    if n < 1e4
        a3 = a .^ 3
        F2 = 1 / 384 .* (6 .* a2 .* (1 .+ u2) .+ 25 .- u .* (31 .* u2 .+ 33) .* a3) ./ a3
    else
        F2 = 0.0
    end
    if n < 1e3
        u4 = u .^ 4
        a5 = a .^ 5
        R30 = u .* (2595 .+ 6350 .* u2 .+ 3779 .* u4) ./ 15360
        R31 = -(31 .* u2 .+ 11) ./ 1024
        R32 = u ./ 512
        R33 = -25 / 3072
        R35 = -1073 / 5120
        F3 = R30 .+ R35 ./ a5 .+ (1 .+ u2) .* (R31 ./ a .+ R32 ./ a2 .+ R33 ./ a .^ 3)
    else
        F3 = 0.0
    end
    t = F0 .+ F1 .* vn^2 .+ F2 .* vn^4 .+ F3 .* vn^6
    x = cos.(t)

    # Weights:
    if nout > 1
        W0 = 1.0
        W1 = 1 / 8 .* (ua .+ a2 .- 1) ./ a .^ 2
        if n < 1e4
            a3 = a .^ 3
            a4 = a2 .^ 2
            u4 = u .^ 4
            W2 = 1 / 384 .* (81 .- 31 .* ua .- 3 .* (1 .- 2 .* u2) .* a2 .+ 6 .* u .* a3 .-
                             (27 .+ 84 .* u2 .+ 56 .* u4) .* a4) ./ a4
        else
            W2 = 0.0
        end
        if n < 1e3
            u3 = u .^ 3
            u4 = u .^ 4
            u5 = u .^ 5
            u6 = u3 .^ 2
            a3 = a .^ 3
            a4 = a2 .^ 2
            a5 = a .^ 5
            a6 = a3 .^ 2
            Q30 = 187 / 96 .* u4 .+ 295 / 256 .* u2 .+ 151 / 160 .* u6 .+ 153 / 1024
            Q31 = -119 / 768 .* u .^ 3 .- 35 / 384 .* u5 .- 65 / 1024 .* u
            Q32 = 5 / 512 .+ 7 / 384 .* u4 .+ 15 / 512 .* u2
            Q33 = u3 ./ 512 .- 13 / 1536 .* u
            Q34 = -7 / 384 .* u .^ 2 .+ 53 / 3072
            Q35 = 3749 / 15360 .* u
            Q36 = -1125 / 1024
            W3 = Q30 .+ Q31 ./ a .+ Q32 ./ a2 .+ Q33 ./ a3 .+ Q34 ./ a4 .+ Q35 ./ a5 .+ Q36 ./ a6
        else
            W3 = 0.0
        end
        Jk2 = _legpts_bessel12atj0k(m)
        w = 2 ./ ((Jk2 ./ vn .^ 2) .* (a ./ sin.(a)) .* (W0 .+ W1 .* vn^2 .+ W2 .* vn^4 .+ W3 .* vn^6))
    else
        w = Float64[]
    end

    # Barycentric weights:
    if nout > 2
        v = sin.(t) ./ sqrt.(2 ./ w)
        v = v ./ v[end]
    else
        v = Float64[]
    end

    # Reflect:
    if iseven(n)
        x = [-x; x[end:-1:1]]
        w = isempty(w) ? w : [w; w[end:-1:1]]
        v = isempty(v) ? v : [v; v[end:-1:1]]
        t = [pi .- t; t[end:-1:1]]
    else
        x = [-x[1:end-1]; 0.0; x[end-1:-1:1]]
        w = isempty(w) ? w : [w[1:end]; w[end-1:-1:1]]
        v = isempty(v) ? v : [v[1:end]; v[end-1:-1:1]]
        t = [pi .- t; t[end-1:-1:1]]
    end
    return x, w, v, t
end

function _legpts_bessel12atj0k(m)
    Jk2 = zeros(max(m, 10))
    Jk2[1:10] = [0.2695141239419169, 0.1157801385822037, 0.07368635113640822,
        0.05403757319811628, 0.04266142901724309, 0.03524210349099610,
        0.03002107010305467, 0.02614739149530809, 0.02315912182469139,
        0.02078382912226786]
    if m <= 10
        return Jk2[1:m]
    end
    k = collect(11:m)
    ak = pi .* (k .- 0.25)
    ak2inv = (1 ./ ak) .^ 2
    c = [-171497088497 / 15206400, 461797 / 1152, -172913 / 8064, 151 / 80, -7 / 24, 0, 2]
    Jk2[k] = 1 ./ (pi .* ak) .* (c[7] .+ ak2inv .^ 2 .* (c[5] .+ ak2inv .* (c[4] .+
             ak2inv .* (c[3] .+ ak2inv .* (c[2] .+ ak2inv .* c[1])))))
    return Jk2
end

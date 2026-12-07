# Port of jacpts.m (Gauss-Jacobi points and weights).

# The public selectors choose a rule at runtime. Compile the selected worker
# independently, keeping the result of the selection typed for normalization.
Base.@nospecializeinfer @noinline function _quadrature_run(
        ::Type{Result}, @nospecialize(rule::Function), args::Tuple) where {Result}
    return rule(args...)::Result
end

"""
    x = jacpts(n, alpha, beta)
    x = jacpts(n, alpha, beta, interval)
    x = jacpts(n, alpha, beta, method)          (method = "default", "GW", "ASY", "REC")
    x = jacpts(n, alpha, beta, interval, method)
    x, w, v = jacpts(n, alpha, beta, ...; nargout=3)

Port of jacpts.m: Gauss-Jacobi nodes `x` (column Vector), weights `w` (MATLAB
row vector, returned as a Vector) and barycentric weights `v` for the weight
function (1-x)^alpha (1+x)^beta.  Outputs beyond `x` are returned (as a
tuple) only when `nargout > 1`. Pass `execution=ExecutionOptions(threading=:serial)`
to force serial execution on the large asymptotic route.
"""
function jacpts(n::Real, a::Real, b::Real, int = nothing, meth = nothing; nargout::Int = 1,
                execution::ExecutionOptions = ExecutionOptions())
    interval = [-1.0, 1.0]
    method = "default"
    method_set = false

    if a <= -1 || b <= -1
        cheb_error("CHEBFUN:jacpts:sizeAB", "Alpha and beta must be greater than -1.")
    elseif a != b && max(a, b) > 5
        cheb_warn("CHEBFUN:jacpts:largeAB",
                  "ALPHA~=BETA and MAX(ALPHA, BETA) > 5. Results may not be accurate.")
    end

    if int !== nothing
        if meth !== nothing
            interval = floatvec(int)
            method = String(meth)
            method_set = true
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
                cheb_error("CHEBFUN:jacpts:glr", "The GLR algorithm is no longer supported.")
            end
            cheb_error("CHEBFUN:jacpts:inputs", "Unrecognised input string: " * method)
        end
    end

    if any(isinf, interval)
        cheb_error("CHEBFUN:jacpts:infinterval",
                   "JACPTS() does not yet support infinite intervals")
    elseif length(interval) > 2
        cheb_warn("CHEBFUN:legpts:domain",
                  "Piecewise intervals are not supported and will be ignored.")
        interval = interval[[1, end]]
    end

    if n < 0
        cheb_error("CHEBFUN:jacpts:n", "First input should be a positive number.")
    end
    n = Int(n)
    n == 0 && return _point_grids_legacy_output(nargout, Float64[], Float64[], Float64[])
    selector = method_set ? QuadratureOptions(method=Symbol(lowercase(method))).method : _QUAD_AUTO
    a, b = promote(float(a), float(b))
    d = (interval[1], interval[2])
    if n > 1 && a == b == 0.5
        # MATLAB's legacy call uses the preferred Chebyshev domain here.
        points = chebpts(n + 2, 2)::Vector{Float64}
        return _point_grids_legacy_output(nargout, _jacpts_second_kind(points, n, d, a, b)...)
    end
    budget = _execution_budget(execution)
    rule = _jacpts_rule(n, a, b, d, selector, nargout > 2, budget; legacy=true)
    return _point_grids_legacy_output(nargout, rule...)
end

function _jacpts_rule(n::Int, a::T, b::T, interval::Tuple{R,R}, method::_QuadratureMethod,
                      barycentric::Bool, budget::Int; backend::Bool = true,
                      legacy::Bool = false) where {T<:AbstractFloat,R<:Number}
    if n == 0
        return Float64[], Float64[], Float64[]
    elseif n == 1
        x0 = (b - a) / ((a + 1) + (b + 1))
        x = [(interval[2] - interval[1]) / 2 * (x0 + 1) + interval[1]]
        w = [(interval[2] - interval[1])^(a + b + 1) * beta(a + 1, b + 1)]
        return x, w, [1.0]
    end

    # Special cases:
    if a == b
        if a == 0           # Gauss-Legendre: alpha = beta = 0
            selector = method === _QUAD_AUTO ? _QUAD_DEFAULT : method
            x, w, v, _ = _quadrature_run(NTuple{4,Vector{Float64}}, _legpts_rule,
                                          (n, _POINTS_INTERVAL, selector, 3))
            x, w = _jacpts_rescale(x, w, interval, a, b)
            return x, w, v
        elseif a == -0.5    # Gauss-Chebyshev: alpha = beta = -.5
            x = _chebpts_scaleNodes(_chebpts_nodes(ChebTech1, n), interval)
            v = _chebpts_barycentric(ChebTech1, n)
            w = fill(pi / n, n)
            _, w = _jacpts_rescale(x, w, interval, a, b)
            return x, w, v
        elseif a == 0.5 || (!legacy && Float64(a + 0.5) == 1)
            # The Gegenbauer shift can also round a neighboring exponent to λ = 1.
            return _jacpts_second_kind(_chebpts_nodes(ChebTech2, n + 2), n, interval, a, b)
        else                # Gauss-Gegenbauer: alpha = beta
            lambda = a + 0.5
            result = T === R === Float64 ? NTuple{3,Vector{Float64}} : NTuple{3,Vector}
            return _quadrature_run(result, _jacpts_gegenbauer, (n, lambda, [interval...]))
        end
    end

    if backend && method === _QUAD_AUTO && _jacpts_backend_qualified(n, a, b)
        # For these nonsymmetric parameters the pinned FastGaussQuadrature
        # 1.3.0 selector always uses its recurrence (n ≤ 100, max(a,b) < 5).
        x, w = _quadrature_run(NTuple{2,Vector{Float64}}, FastGaussQuadrature.jacobi_rec, (n, a, b))
        v = barycentric ? _point_grids_barycentric(x, w) : Float64[]
        x, w = _jacpts_rescale(x, w, interval, a, b)
        return x, w, v
    end

    # Choose an algorithm:
    result = T === Float64 ? NTuple{3,Vector{Float64}} : NTuple{3,Vector}
    if n < 20 || (n < 100 && method === _QUAD_AUTO) || method === _QUAD_REC
        x, w, v = _quadrature_run(result, _jacpts_rec, (n, a, b))
    elseif method === _QUAD_GW
        x, w, v = _quadrature_run(result, _jacpts_gw, (n, a, b))
    else
        x, w, v = _quadrature_run(result, _jacpts_asy, (n, a, b, budget))
    end

    # Compute the constant for the weights:
    if method !== _QUAD_GW
        if n >= 100
            cte1 = _jacpts_ratioOfGammaFunctions(n + a + 1, b)
            cte2 = _jacpts_ratioOfGammaFunctions(n + 1, b)
            C = 2^(a + b + 1) * (cte2 / cte1)
        else
            C = 2^(a + b + 1) * exp(loggamma(n + a + 1) - loggamma(n + a + b + 1) +
                                    loggamma(n + b + 1) - loggamma(n + 1))
        end
        w = C .* w
    end

    # Scale the nodes and quadrature weights:
    x, w = _jacpts_rescale(x, w, interval, a, b)

    # Scale the barycentric weights:
    if barycentric
        v .= abs.(v)
        for i in 2:2:length(v)
            v[i] = -v[i]
        end
        v ./= maximum(abs, v)
    end
    return x, w, v
end

_jacpts_gegenbauer(n, lambda, interval) = ultrapts(n, lambda, interval; nargout=3)

function _jacpts_grid_rule(grid::JacobiGrid{R}, n::Integer, options::QuadratureOptions,
                           barycentric::Bool, execution::ExecutionOptions) where {R}
    n = _point_grids_count(n)
    a, b = grid.alpha, grid.beta
    method = options.method
    lo, hi = grid.interval
    budget = _execution_budget(execution)
    check_endpoint = method === _QUAD_AUTO && n > 0 && min(a, b) < -0.5 &&
                     isfinite(lo) && isfinite(hi) && lo < hi
    if abs(a) == abs(b) == 0.5 && method === _QUAD_AUTO
        x, w = _jacpts_chebyshev_rule(n, a, b)
        v = barycentric ? _jacpts_chebyshev_barycentric(w, a, b) : R[]
        x, w = _jacpts_rescale(x, w, grid.interval, a, b)
    elseif R === Float64 || n <= 1
        x, w, v = _jacpts_rule(n, a, b, grid.interval, method, barycentric, budget)
    else
        # The ultraspherical and asymptotic Bessel kernels use doubles.
        # Keep the grid endpoints and the weight scaling in grid precision.
        a64, b64 = Float64(a), Float64(b)
        # If conversion reaches -1, the double-precision rule is undefined.
        if check_endpoint && min(a64, b64) <= -1
            return _quadrature_run(NTuple{3,Vector{R}}, _jacpts_endpoint_rule, (grid, n, barycentric))
        end
        x, w, v = _jacpts_rule(n, a64, b64, _POINTS_INTERVAL, method,
                               barycentric, 1; backend=false)
        x, w = _jacpts_rescale(_point_grids_cast(R, x), _point_grids_cast(R, w), grid.interval, a, b)
    end
    xr = _point_grids_cast(R, x)::Vector{R}
    wr = _point_grids_cast(R, w)::Vector{R}
    if check_endpoint && !_jacpts_valid_rule(xr, wr, grid.interval)
        return _quadrature_run(NTuple{3,Vector{R}}, _jacpts_endpoint_rule, (grid, n, barycentric))
    end
    return xr, wr, _point_grids_cast(R, v)::Vector{R}
end

function _jacpts_valid_rule(x, w, interval)
    previous, hi = interval
    @inbounds for i in eachindex(x, w)
        previous < x[i] < hi && isfinite(w[i]) || return false
        previous = x[i]
    end
    return true
end

# The destination of every MPFR operation carries its working precision.
# Julia 1.11's ordinary BigFloat operations use a process-wide default.
# The final C argument is MPFR_RNDN (round to nearest).
struct _JacptsExtended
    value::BigFloat
end

for (op, mpfr) in ((:+, :mpfr_add), (:-, :mpfr_sub), (:*, :mpfr_mul), (:/, :mpfr_div),
                  (:^, :mpfr_pow))
    @eval function Base.$op(a::_JacptsExtended, b::_JacptsExtended)
        z = BigFloat(; precision=precision(a.value))
        ccall(($(QuoteNode(mpfr)), Base.MPFR.libmpfr), Cint,
              (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Cint), z, a.value, b.value, 0)
        return _JacptsExtended(z)
    end
end

for (op, mpfr) in ((:sqrt, :mpfr_sqrt), (:exp, :mpfr_exp), (:abs, :mpfr_abs), (:-, :mpfr_neg))
    @eval function Base.$op(a::_JacptsExtended)
        z = BigFloat(; precision=precision(a.value))
        ccall(($(QuoteNode(mpfr)), Base.MPFR.libmpfr), Cint,
              (Ref{BigFloat}, Ref{BigFloat}, Cint), z, a.value, 0)
        return _JacptsExtended(z)
    end
end

Base.isless(a::_JacptsExtended, b::_JacptsExtended) = isless(a.value, b.value)

function _jacpts_endpoint_loggamma(a::_JacptsExtended)
    z = BigFloat(; precision=precision(a.value))
    ccall((:mpfr_lngamma, Base.MPFR.libmpfr), Cint,
          (Ref{BigFloat}, Ref{BigFloat}, Cint), z, a.value, 0)
    return _JacptsExtended(z)
end

_jacpts_endpoint_round(::Type{R}, x::BigFloat, bits) where {R} = R(x)
_jacpts_endpoint_round(::Type{BigFloat}, x::BigFloat, bits) =
    BigFloat(x, RoundNearest; precision=bits)

@noinline function _jacpts_endpoint_rule(grid::JacobiGrid{R}, n::Int,
                                         barycentric::Bool) where {R}
    a, b = grid.alpha, grid.beta
    output_bits = precision(R)
    input_bits = max(output_bits, precision(a), precision(b), maximum(precision, grid.interval))
    initial(x) = _JacptsExtended(BigFloat(x, RoundNearest; precision=input_bits))
    small = (initial(min(a, b)) + initial(1)).value
    large = (initial(max(a, b)) + initial(1)).value
    # The endpoint gap scales as min(a+1,b+1)/(n*(n+a+b+1)).
    # Keep enough bits to resolve it through diagonalization and mapping.
    bits = input_bits + max(0, -exponent(small)) + max(0, exponent(large)) +
           2ndigits(n; base=2) + 32
    wide(x) = _JacptsExtended(BigFloat(x, RoundNearest; precision=bits))
    zero_, one_, two = wide(0), wide(1), wide(2)
    a1, b1 = wide(a) + one_, wide(b) + one_
    s = a1 + b1
    d = Vector{_JacptsExtended}(undef, n)
    e = fill(zero_, n)
    z = fill(zero_, n)
    d[1] = (b1 - a1) / s
    z[1] = one_
    if n > 1
        e[1] = two * sqrt(a1 * b1 / (s + one_)) / s
    end
    for i in 2:n
        k = wide(i - 1)
        t = (k - one_) * two + s
        u = t + two
        d[i] = (b1 - a1) * (s - two) / (t * u)
        if i < n
            e[i] = two / u * sqrt((k + one_) * (k + a1) * (k + b1) * (k - one_ + s) /
                                 ((u - one_) * (u + one_)))
        end
    end
    _jacpts_endpoint_ql!(d, e, z, zero_, one_, wide("0x1p-$(bits - 8)"))

    lo, hi = grid.interval
    left = wide(lo)
    width = wide(hi) - left
    lgamma = _jacpts_endpoint_loggamma
    mass = width^(s - one_) * exp(lgamma(a1) + lgamma(b1) - lgamma(s))
    x = Vector{R}(undef, n)
    w = similar(x)
    v = barycentric ? similar(x) : R[]
    magnitudes = barycentric ? similar(d) : _JacptsExtended[]
    for (j, i) in enumerate(sortperm(d))
        node = left + width * ((one_ + d[i]) / two)
        xr = _jacpts_endpoint_round(R, node.value, output_bits)
        # Use the closest interior representable value if rounding lands on
        # an endpoint. The weight uses the unrounded eigenpair.
        if xr <= lo
            xr = nextfloat(R === BigFloat ? BigFloat(lo, RoundDown; precision=output_bits) : lo)
        elseif xr >= hi
            xr = prevfloat(R === BigFloat ? BigFloat(hi, RoundUp; precision=output_bits) : hi)
        end
        x[j] = xr
        w[j] = _jacpts_endpoint_round(R, (mass * z[i] * z[i]).value, output_bits)
        if barycentric
            magnitudes[j] = abs(z[i]) * sqrt((one_ - d[i]) * (one_ + d[i]))
        end
    end
    if barycentric
        scale = maximum(magnitudes)
        for j in eachindex(v)
            value = magnitudes[j] / scale
            v[j] = _jacpts_endpoint_round(R, (isodd(j) ? value : -value).value, output_bits)
        end
    end
    _jacpts_valid_rule(x, w, grid.interval) && all(>(0), w) ||
        throw(ArgumentError("Jacobi rule cannot be represented on the requested interval"))
    return x, w, v
end

# Implicit QL on the Jacobi tridiagonal, accumulating only the first
# eigenvector row for Golub–Welsch weights (Elhay and Kautsky, Algorithm 655).
function _jacpts_endpoint_ql!(d, e, z, zero_, one_, tol)
    n = length(d)
    for l in 1:n
        iterations = 0
        while true
            m = l
            while m < n && isless(tol, abs(e[m]))
                m += 1
            end
            m == l && break
            iterations += 1
            iterations <= 64 || error("Jacobi tridiagonal QL iteration did not converge")

            g = (d[l+1] - d[l]) / (e[l] + e[l])
            r = sqrt(g * g + one_)
            g = d[m] - d[l] + e[l] / (g + (isless(g, zero_) ? -r : r))
            s = c = one_
            p = zero_
            split = false
            for i in m-1:-1:l
                f, b = s * e[i], c * e[i]
                r = sqrt(f * f + g * g)
                e[i+1] = r
                if iszero(r.value)
                    d[i+1] -= p
                    split = true
                    break
                end
                s, c = f / r, g / r
                g = d[i+1] - p
                r = (d[i] - g) * s + (c + c) * b
                p = s * r
                d[i+1] = g + p
                g = c * r - b
                z[i], z[i+1] = c * z[i] - s * z[i+1], s * z[i] + c * z[i+1]
            end
            e[m] = zero_
            if !split
                d[l] -= p
                e[l] = g
            end
        end
    end
    return nothing
end

function _jacpts_second_kind(points, n::Int, interval, a, b)
    x = points[2:n+1]
    w = pi / (n + 1) .* (1 .- x .^ 2)
    v = 1 .- x .^ 2
    v[2:2:end] .= -v[2:2:end]
    x, w = _jacpts_rescale(x, w, interval, a, b)
    return x, w, v
end

function nodes(grid::JacobiGrid, n::Integer; options::QuadratureOptions = QuadratureOptions(),
               execution::ExecutionOptions = ExecutionOptions())
    return _jacpts_grid_rule(grid, n, options, false, execution)[1]
end

function quadrature(grid::JacobiGrid, n::Integer; options::QuadratureOptions = QuadratureOptions(),
                    execution::ExecutionOptions = ExecutionOptions())
    x, w, _ = _jacpts_grid_rule(grid, n, options, false, execution)
    return x, w
end

function barycentric_weights(grid::JacobiGrid, n::Integer;
                             options::QuadratureOptions = QuadratureOptions(),
                             execution::ExecutionOptions = ExecutionOptions())
    return _jacpts_grid_rule(grid, n, options, true, execution)[3]
end

# Ordered Gaussian T/U/V/W formulas, with endpoint-relative angles for
# weights outside the qualified backend range.
function _jacpts_chebyshev_rule(n::Int, a::R, b::R) where {R<:AbstractFloat}
    if R === Float64 && n <= 65_536
        if a == b
            x, w = (a < 0 ? FastGaussQuadrature.gausschebyshevt(n) :
                            FastGaussQuadrature.gausschebyshevu(n))::Tuple{Vector{R},Vector{R}}
            @inbounds for i in 1:fld(n, 2)
                x[i] = -x[n+1-i]
                w[i] = w[n+1-i]
            end
            isodd(n) && (x[cld(n, 2)] = 0)
            return x, w
        end
        return (a < 0 ? FastGaussQuadrature.gausschebyshevv(n) :
                        FastGaussQuadrature.gausschebyshevw(n))::Tuple{Vector{R},Vector{R}}
    end
    x = Vector{R}(undef, n)
    w = similar(x)
    for i in eachindex(x)
        k = n + 1 - i
        if a == b
            if a < 0
                x[i] = sinpi(R(2i - n - 1) / (2n))
                w[i] = R(pi) / n
            else
                x[i] = sinpi(R(2i - n - 1) / (2n + 2))
                w[i] = R(pi) / (n + 1) * sinpi(R(min(i, k)) / (n + 1))^2
            end
        else
            num = a < 0 ? 2k - 1 : 2k
            x[i] = sinpi(R(2n + 1 - 2num) / (4n + 2))
            w[i] = 4R(pi) / (2n + 1) * sinpi(R(a < 0 ? i : k) / (2n + 1))^2
        end
    end
    return x, w
end

function _jacpts_chebyshev_barycentric(w::Vector{R}, a::R, b::R) where {R<:AbstractFloat}
    n = length(w)
    v = similar(w)
    n == 0 && return v
    second_kind = a == b == 0.5
    denominator = second_kind ? n + 1 : (a == b ? 2n : 2n + 1)
    step = second_kind ? 1 : 2
    offset = a < 0 ? 1 : 0
    scale = zero(R)
    @inbounds for i in eachindex(w)
        numerator = step * (n + 1 - i) - offset
        s = sinpi(R(min(numerator, denominator - numerator)) / R(denominator))
        magnitude = sqrt(w[i]) * s
        v[i] = isodd(i) ? magnitude : -magnitude
        scale = max(scale, magnitude)
    end
    v ./= scale
    return v
end

function _jacpts_rescale(x, w, interval, a, b)
    if !(interval[1] == -1 && interval[2] == 1)
        c1 = (interval[1] + interval[2]) / 2
        c2 = (interval[2] - interval[1]) / 2
        w = c2^(a + b + 1) .* w
        x = c1 .+ c2 .* x
    end
    return x, w
end

function _jacpts_ratioOfGammaFunctions(m, delta)
    m = float(m)
    delta = float(delta)
    # Taylor series in expansion
    ds = 0.5 * delta^2 / (m - 1)
    s = ds
    j = 1
    while abs(ds / s) > eps() / 100
        j = j + 1
        ds = -delta * (j - 1) / (j + 1) / (m - 1) * ds
        s = s + ds
    end
    p2 = exp(s) * sqrt(1 + delta / (m - 1)) * (m - 1)^delta
    # Stirling's series:
    return p2 * (_stirling_f(m + delta - 1) / _stirling_f(m - 1))
end

# -------------------- Golub-Welsch --------------------
function _jacpts_gw(n, a, b)
    ab = a + b
    ii = collect(2:n-1)
    abi = 2 .* ii .+ ab
    aa = [(b - a) / (2 + ab);
        (b^2 - a^2) ./ ((abi .- 2) .* abi);
        (b^2 - a^2) / ((2 * n - 2 + ab) * (2 * n + ab))]
    bb = [2 * sqrt((1 + a) * (1 + b) / (ab + 3)) / (ab + 2);
        2 .* sqrt.(ii .* (ii .+ a) .* (ii .+ b) .* (ii .+ ab) ./ (abi .^ 2 .- 1)) ./ abi]
    TT = diagm(1 => bb, 0 => aa, -1 => bb)     # Jacobi matrix.
    x, V = eigen(Symmetric(TT))               # Eigenvalue decomposition.
    w = V[1, :] .^ 2 .* 2^(ab + 1) .* beta(a + 1, b + 1)   # Quadrature weights.
    v = sqrt.(1 .- x .^ 2) .* abs.(V[1, :])                 # Barycentric weights.
    return collect(x), w, v
end

# -------------------- Recurrence + Newton --------------------
function _jacpts_rec(n, a, b, tol = sqrt(eps()) / 1000)
    x1, ders1 = _jacpts_rec_main(n, a, b, true, tol)   # Nodes and P_n'(x)
    x2, ders2 = _jacpts_rec_main(n, b, a, false, tol)  # Nodes and P_n'(x)
    x = [-x2[end:-1:1]; x1]
    ders = [ders2[end:-1:1]; ders1]
    w = 1 ./ ((1 .- x .^ 2) .* ders .^ 2)         # Quadrature weights
    v = 1 ./ ders                                 # Barycentric weights
    return x, w, v
end

function _jacpts_rec_main(n, a, b, flag, tol = sqrt(eps()) / 1000)
    r = flag ? collect(cld(n, 2):-1:1) : collect(fld(n, 2):-1:1)
    C = (2 .* r .+ a .- 0.5) .* pi ./ (2 * n + a + b + 1)
    T = C .+ 1 / (2 * n + a + b + 1)^2 .* ((0.25 - a^2) .* cot.(0.5 .* C) .- (0.25 - b^2) .* tan.(0.5 .* C))
    x = cos.(T)
    dx = [Inf]
    l = 0
    while norm(dx, Inf) > tol && l < 10
        l = l + 1
        P, PP = _jacpts_eval_Jac(x, n, a, b)
        dx = -P ./ PP
        x = x .+ dx
    end
    _, PP = _jacpts_eval_Jac(x, n, a, b)
    return x, PP
end

function _jacpts_eval_Jac(x, n, a, b)
    ab = a + b
    P = 0.5 .* (a - b .+ (ab + 2) .* x)
    Pm1 = ones(length(x))
    Pp = fill(0.5 * (ab + 2), length(x))
    Ppm1 = zeros(length(x))
    if n == 0
        P = Pm1
        Pp = Ppm1
    end
    for k in 1:n-1
        A = 2 * (k + 1) * (k + ab + 1) * (2 * k + ab)
        B = (2 * k + ab + 1) * (a^2 - b^2)
        C = (2 * k + ab) * (2 * k + ab + 1) * (2 * k + ab + 2)
        D = 2 * (k + a) * (k + b) * (2 * k + ab + 2)
        Pa1 = ((B .+ C .* x) .* P .- D .* Pm1) ./ A
        Ppa1 = ((B .+ C .* x) .* Pp .+ C .* P .- D .* Ppm1) ./ A
        Pm1 = P
        P = Pa1
        Ppm1 = Pp
        Pp = Ppa1
    end
    return P, Pp
end

# -------------------- Hale-Townsend asymptotics --------------------
function _jacpts_asy(n::Int, a::T, b::T, budget::Int = 1) where {T<:Real}
    if n <= 20     # Use only boundary formula:
        xbdy, wbdy, vbdy = _jacpts_asy2(n, a, b, cld(n, 2))
        xbdy2, wbdy2, vbdy2 = _jacpts_asy2(n, b, a, fld(n, 2))
        x = [-xbdy2[end:-1:1]; xbdy]
        w = [wbdy2[end:-1:1]; wbdy]
        v = [vbdy2[end:-1:1]; vbdy]
        rule = (x, w, v)
        return T === Float64 ? rule::NTuple{3,Vector{Float64}} : rule
    end

    # Determine switch between interior and boundary regions:
    nbdy = 10
    bdyidx1 = n-(nbdy-1):n
    bdyidx2 = nbdy:-1:1

    # Interior formula:
    result = T === Float64 ? NTuple{3,Vector{Float64}} : NTuple{3,Vector}
    x, w, v = _quadrature_run(result, _jacpts_asy1, (n, a, b, nbdy, budget))

    # Boundary formula (right):
    xbdy, wbdy, vbdy = _jacpts_asy2(n, a, b, nbdy)
    x[bdyidx1] = xbdy
    w[bdyidx1] = wbdy
    v[bdyidx1] = vbdy

    # Boundary formula (left):
    if a != b
        xbdy, wbdy, vbdy = _jacpts_asy2(n, b, a, nbdy)
    end
    x[bdyidx2] = -xbdy
    w[bdyidx2] = wbdy
    v[bdyidx2] = vbdy
    return x, w, v
end

function _jacpts_asy1(n::Int, a::Real, b::Real, nbdy::Int, budget::Int = 1)
    # Approximate roots via asymptotic formula.
    K = (2 .* collect(n:-1:1) .+ a .- 0.5) .* pi ./ (2 * n + a + b + 1)
    tt = K .+ 1 / (2 * n + a + b + 1)^2 .* ((0.25 - a^2) .* cot.(0.5 .* K) .- (0.25 - b^2) .* tan.(0.5 .* K))

    # Preserve the selection and convergence tests of each half.
    right = tt[tt .<= pi / 2]
    mint = right[end-nbdy+1]
    f1 = findfirst(<(mint), right)
    ridx = 1:max((f1 === nothing ? 0 : f1) - 1, 1)
    left = pi .- tt[1:n-length(right)]
    mint = left[nbdy]
    f2 = findfirst(>(mint), left)
    lidx = max(f2 === nothing ? 0 : f2, 1):length(left)

    T = eltype(tt)
    return _jacpts_asy1_halves(n, T(a), T(b), left, lidx, right, ridx, budget)
end

function _jacpts_asy1_halves(n::Int, a::T, b::T, left::Vector{T}, lidx::UnitRange{Int},
                             right::Vector{T}, ridx::UnitRange{Int}, budget::Int) where {T<:AbstractFloat}
    if T === Float64 && budget > 1 && n >= _JACPTS_THREAD_MIN
        wl, vl, wr, vr = _quadrature_run(NTuple{4,Vector{T}}, _jacpts_threaded_halves,
                                        (n, a, b, left, lidx, right, ridx))
    else
        wr, vr = _jacpts_refine_half!(n, a, b, right, ridx)
        wl, vl = _jacpts_refine_half!(n, b, a, left, lidx)
    end
    return [-cos.(left); cos.(right)], [wl; wr], [vl; vr]
end

function _jacpts_threaded_halves(n, a::T, b::T, left, lidx, right, ridx) where {T}
    # Both halves own their scratch and preserve their serial reductions.
    # Join the background half even if the current half raises an error.
    local left_task, wr, vr
    @sync begin
        left_task = Threads.@spawn :default _jacpts_refine_half!(n, b, a, left, lidx)
        wr, vr = _jacpts_refine_half!(n, a, b, right, ridx)
    end
    wl, vl = fetch(left_task)::NTuple{2,Vector{T}}
    return wl, vl, wr, vr
end

const _JACPTS_THREAD_MIN = 32768
const _JACPTS_INTERIOR_TERMS = 20

struct _JacobiInterior{T}
    n::Int
    a::T
    b::T
    phi::Matrix{T}
    phi2::Matrix{T}
    C::T
    C2::T
end

struct _JacobiInteriorWorkspace{T}
    sc::Matrix{T}
    sin_t::Vector{T}
    cos_t::Vector{T}
    sec_half::Vector{T}
    vals::Vector{T}
    ders::Vector{T}
    next_vals::Vector{T}
    next_ders::Vector{T}
    corrected_cos::Vector{T}
    correction_power::Vector{T}
    correction_sq::Vector{T}
end

function _JacobiInteriorWorkspace(t::Vector{T}) where {T}
    return _JacobiInteriorWorkspace(Matrix{T}(undef, _JACPTS_INTERIOR_TERMS, length(t)),
                                    ntuple(_ -> similar(t), 10)...)
end

function _jacpts_refine_half!(n::Int, a::T, b::T, t::Vector{T}, idx::UnitRange{Int}) where {T<:AbstractFloat}
    params = _jacpts_interior(n, a, b)
    work = _JacobiInteriorWorkspace(t)
    for _ in 1:10
        vals, ders = _jacpts_feval_asy1!(work, params, t, idx, false)
        change = zero(T)
        @inbounds for i in eachindex(t)
            dt = vals[i] / ders[i]
            t[i] += dt
            if i in idx
                change = max(change, abs(dt))
            end
        end
        change > sqrt(eps()) / 100 || break
    end
    vals, ders = _jacpts_feval_asy1!(work, params, t, idx, true)
    t .+= vals ./ ders
    return 1 ./ ders .^ 2, sin.(t) ./ ders
end

function _jacpts_PHI(n, a, b, M)
    j = collect(0:M-2)
    vec_ = (0.5 + a .+ j) .* (0.5 - a .+ j) ./ (j .+ 1) ./ (2 * n + a + b .+ j .+ 2)
    P1 = [1.0; cumprod(vec_)]
    P1[3:4:end] .= -P1[3:4:end]
    P1[4:4:end] .= -P1[4:4:end]
    P2 = eye(M)
    for l in 0:M-1
        jj = collect(0:(M-l-2))
        vv = (0.5 + b .+ jj) .* (0.5 - b .+ jj) ./ (jj .+ 1) ./ (2 * n + a + b .+ jj .+ l .+ 2)
        P2[l+1 .+ (1:length(jj)), l+1] = cumprod(vv)
    end
    return transpose(P1) .* P2
end

function _jacpts_interior(n::Int, a::T, b::T) where {T<:AbstractFloat}
    # Pre-compute the coefficients and normalization for every Newton iterate.
    phi = _jacpts_PHI(n, a, b, _JACPTS_INTERIOR_TERMS)
    phi2 = _jacpts_PHI(n - 1, a, b, _JACPTS_INTERIOR_TERMS)
    dsa = 0.5 * (a^2) / n
    dsb = 0.5 * (b^2) / n
    dsab = 0.25 * (a + b)^2 / n
    ds = dsa + dsb - dsab
    s = ds
    j = 1
    dsold = ds   # to fix a = -b bug.
    while (abs(ds / s) + dsold) > eps() / 10
        dsold = abs(ds / s)
        j = j + 1
        tmp = -(j - 1) / (j + 1) / n
        dsa = tmp * dsa * a
        dsb = tmp * dsb * b
        dsab = 0.5 * tmp * dsab * (a + b)
        ds = dsa + dsb - dsab
        s = s + ds
    end
    p2 = exp(s) * sqrt(2 * pi) * sqrt((n + a) * (n + b) / (2 * n + a + b)) / (2 * n + a + b + 1)
    C = p2 * (_stirling_f(n + a) * _stirling_f(n + b) / _stirling_f(2 * n + a + b)) * 2 / pi
    C2 = C * (a + b + 2 * n) * (a + b + 1 + 2 * n) / (4 * (a + n) * (b + n))
    return _JacobiInterior(n, a, b, phi, phi2, C, C2)
end

function _jacpts_fix_cosine!(work::_JacobiInteriorWorkspace{T}, t::Vector{T}, idx::AbstractVector{Int},
                             included, n::Int, a::T, b::T) where {T}
    tmp, dh, dh2 = work.corrected_cos, work.correction_power, work.correction_sq
    pia = 3.1415927410125732
    pib = -8.742278000372485e-08   # pi - pia
    reverse_k = first(idx) == 1
    fill!(tmp, zero(T))
    @inbounds for i in eachindex(t)
        k = reverse_k ? length(t) + 1 - i : i
        # Hi/lo computation to squeeze an extra digit in the phase.
        ta = Float64(Float32(t[i]))
        tb = t[i] - ta
        hi = n * ta
        lo = n * tb + (a + b + 1) * 0.5 * t[i]
        dh[i] = (hi - (k - 0.25) * pia) + lo - 0.5 * a * pia - (k - 0.25 + 0.5 * a) * pib
        dh2[i] = dh[i] * dh[i]
    end
    sgn = 1
    fact = 1.0
    @inbounds for j in 0:20
        change = zero(T)
        for i in eachindex(t)
            dc = sgn * dh[i] / fact
            tmp[i] += dc
            dh[i] *= dh2[i]
            if i in included
                change = max(change, abs(dc))
            end
        end
        change < eps() / 2000 && break
        sgn = -sgn
        fact = fact * (2 * j + 3) * (2 * j + 2)
    end
    @inbounds for i in 2:2:length(t)
        tmp[i] = -tmp[i]
    end
    loc = first(idx)
    largest = -one(T)
    @inbounds for i in idx
        if abs(tmp[i]) > largest
            loc = i
            largest = abs(tmp[i])
        end
    end
    alpha = (0.5 * (2 * n + a + b + 1)) * t[loc] - 0.5 * (a + 0.5) * pi
    tmp .*= sign(cos(alpha) * tmp[loc])
    return nothing
end

function _jacpts_feval_asy1!(work::_JacobiInteriorWorkspace{T}, params::_JacobiInterior{T},
                            t::Vector{T}, idx::AbstractVector{Int}, flag::Bool) where {T}
    (; n, a, b, phi, phi2, C, C2) = params
    (; sc, sin_t, cos_t, sec_half, vals, ders, next_vals, next_ders, corrected_cos) = work
    L = length(t)
    M = _JACPTS_INTERIOR_TERMS
    included = idx isa AbstractRange ? idx : BitSet(idx)
    flag && _jacpts_fix_cosine!(work, t, idx, included, n, a, b)
    fill!(vals, zero(T))
    fill!(ders, zero(T))
    @inbounds for i in 1:L
        sin_t[i], cos_t[i] = sincos(t[i])
        sec_half[i] = 0.5 * sec(0.5 * t[i])
        csc_half = 0.5 * csc(0.5 * t[i])
        sc[1, i] = one(T)
        for l in 2:M
            sc[l, i] = sc[l-1, i] * csc_half
        end
    end
    phase_offset = 0.5 * (a + 0.5) * pi
    @inbounds for m in 1:M
        freq = 0.5 * (2 * n + a + b + 1 + (m - 1))
        maxterm = zero(T)
        for i in 1:L
            sa, ca = sincos(freq * t[i] - phase_offset)
            if flag && m == 1
                ca = corrected_cos[i]
            end
            ca2 = ca * cos_t[i] + sa * sin_t[i]
            sa2 = sa * cos_t[i] - ca * sin_t[i]
            even = even2 = odd = odd2 = zero(T)
            for l in 1:2:m
                even += phi[m, l] * sc[l, i]
                even2 += phi2[m, l] * sc[l, i]
            end
            for l in 2:2:m
                odd += phi[m, l] * sc[l, i]
                odd2 += phi2[m, l] * sc[l, i]
            end
            dS1 = even * ca
            dS2 = odd * sa
            next_vals[i] = (vals[i] + dS1) + dS2
            next_ders[i] = (ders[i] + even2 * ca2) + odd2 * sa2
            if m > 11 && i in included
                maxterm = max(maxterm, abs(dS1 + dS2))
            end
            for l in 1:m
                sc[l, i] *= sec_half[i]
            end
        end
        m > 11 && maxterm < eps() / 100 && break
        vals, next_vals = next_vals, vals
        ders, next_ders = next_ders, ders
    end

    abn = 2 * n + a + b
    @inbounds for i in 1:L
        val = C * vals[i]
        s2 = C2 * ders[i]
        der = (n * (a - b - abn * cos_t[i]) * val + 2 * (n + a) * (n + b) * s2) / abn / sin_t[i]
        sh, ch = sincos(t[i] / 2)
        # MATLAB uses complex powers for negative real bases.
        denominator = if sh >= 0 && ch >= 0
            _mpower_real(Float64(sh), Float64(a + 0.5)) * _mpower_real(Float64(ch), Float64(b + 0.5))
        else
            real(mpower(sh, a + 0.5) * mpower(ch, b + 0.5))
        end
        scale = 1 / denominator
        vals[i] = val * scale
        ders[i] = der * scale
    end
    return vals, ders
end

# Keep the qualified compatibility binding for callers of the old evaluator.
function _jacpts_feval_asy1(n, a, b, t, idx, flag)
    T = eltype(t)
    selected = eachindex(t)[idx]
    selected = selected isa Int ? (selected:selected) : vec(selected)
    return _jacpts_feval_asy1!(_JacobiInteriorWorkspace(t), _jacpts_interior(Int(n), T(a), T(b)),
                              t, selected, flag)
end

function _jacpts_asy2(n, a, b, npts)
    # Use 10 asymptotic terms for the Bessel roots:
    smallK = min(30, npts)
    jk = besselroots(a, min(npts, smallK))
    # Use asymptotic formula for the remaining roots:
    if npts > smallK
        mu = 4 * float(a)^2
        a8 = 8 .* (collect(length(jk)+1:npts) .+ 0.5 * a .- 0.25) .* pi
        jk2 = 0.125 .* a8 .- (mu - 1) ./ a8 .- 4 * (mu - 1) * (7 * mu - 31) / 3 ./ a8 .^ 3 .-
              32 * (mu - 1) * (83 * mu .^ 2 - 982 * mu + 3779) / 15 ./ a8 .^ 5 .-
              64 * (mu - 1) * (6949 * mu^3 - 153855 * mu^2 + 1585743 * mu - 6277237) / 105 ./ a8 .^ 7
        jk = [jk; jk2]
    end
    jk = real.(jk[1:npts])

    # Approximate roots via asymptotic formula: (see Olver 1974)
    rho = n + 0.5 * (a + b + 1)
    phik = jk ./ rho
    t = phik .+ ((a^2 - 0.25) .* (1 .- phik .* cot.(phik)) ./ (2 .* phik) .-
                 0.25 * (a^2 - b^2) .* tan.(0.5 .* phik)) ./ rho^2

    # Only first half (x > 0):
    if any(t .> 1.1 * pi / 2)
        cheb_warn("CHEBFUN:jacpts:asy2:theta", "Theta > pi/2. Result may be inaccurate.")
    end

    # Compute higher terms:
    tB1, A2, tB2, A3 = _jacpts_asy2_higherterms(a, b, t, n)

    feval_asy2 = (t) -> _jacpts_feval_asy2(n, a, b, rho, t, tB1, A2, tB2, A3)

    dt = [Inf]
    j = 0
    # Newton iteration:
    while norm(dt, Inf) > sqrt(eps()) / 200 && j < 10
        vals, ders = feval_asy2(t)    # Evaluate via asymptotic formula.
        dt = vals ./ ders             # Newton update.
        t = t .+ dt                   # Next iterate.
        j = j + 1
    end
    vals, ders = feval_asy2(t)        # Evaluate via asymptotic formula.
    dt = vals ./ ders                 # Newton update
    t = t .+ dt

    # flip:
    t = t[npts:-1:1]
    ders = ders[npts:-1:1]
    # vals = vals(npts:-1:1);

    # Revert to x-space:
    x = cos.(t)
    w = 1 ./ ders .^ 2
    v = sin.(t) ./ ders
    return x, w, v
end

function _jacpts_feval_asy2(n, a, b, rho, t, tB1, A2, tB2, A3)
    # Useful constants:
    rho2 = n + 0.5 * (a + b - 1)
    A = (0.25 - a^2)
    B = (0.25 - b^2)

    # Evaluate the Bessel functions:
    Ja = besselj.(a, rho .* t)
    Jb = besselj.(a + 1, rho .* t)
    Jbb = besselj.(a + 1, rho2 .* t)
    # flag = 1: Using Taylor series of Bessel function.
    Jab = _jacpts_besselTaylor(-t, rho .* t, a)

    # Evaluate functions for recursive definition of coefficients:
    gt = A .* (cot.(t ./ 2) .- (2 ./ t)) .- B .* tan.(t ./ 2)
    gtdx = A .* (2 ./ t .^ 2 .- 0.5 .* csc.(t ./ 2) .^ 2) .- 0.5 * B .* sec.(t ./ 2) .^ 2
    tB0 = 0.25 .* gt
    A10 = a * (A + 3 * B) / 24
    A1 = gtdx ./ 8 .- (1 + 2 * a) / 8 .* gt ./ t .- gt .^ 2 ./ 32 .- A10
    # Higher terms:
    tB1t = tB1(t)
    A2t = A2(t)

    # VALS:
    vals = Ja .+ Jb .* tB0 ./ rho .+ Ja .* A1 ./ rho^2 .+ Jb .* tB1t ./ rho^3 .+ Ja .* A2t ./ rho^4
    # DERS:
    vals2 = Jab .+ Jbb .* tB0 ./ rho2 .+ Jab .* A1 ./ rho2^2 .+ Jbb .* tB1t ./ rho2^3 .+ Jab .* A2t ./ rho2^4

    # Higher terms (not needed for n > 1000).
    tB2t = tB2(t)
    A3t = A3(t)
    vals = vals .+ Jb .* tB2t ./ rho^5 .+ Ja .* A3t ./ rho^6
    vals2 = vals2 .+ Jbb .* tB2t ./ rho2^5 .+ Jab .* A3t ./ rho2^6

    # Constant out the front (Computed accurately!)
    ds = 0.5 * (a^2) / n
    s = ds
    jj = 1
    while abs(ds / s) > eps() / 10
        jj = jj + 1
        ds = -(jj - 1) / (jj + 1) / n * (ds * a)
        s = s + ds
    end
    p2 = exp(s) * sqrt((n + a) / n) * (n / rho)^a
    C = p2 * (_stirling_f(n + a) / _stirling_f(n)) / sqrt(2)

    # Scaling:
    valstmp = C .* vals
    denom = sin.(t ./ 2) .^ (a + 0.5) .* cos.(t ./ 2) .^ (b + 0.5)
    vals = sqrt.(t) .* valstmp ./ denom

    # Relation for derivative:
    C2 = C * n / (n + a) * (rho / rho2)^a
    ders = (n .* (a - b .- (2 * n + a + b) .* cos.(t)) .* valstmp .+ 2 * (n + a) * (n + b) * C2 .* vals2) ./
           (2 * n + a + b)
    ders = ders .* (sqrt.(t) ./ (denom .* sin.(t)))
    return vals, ders
end

# besselj for real order and real argument, with MATLAB's complex result for
# negative arguments and non-integer orders.
function _mbesselj(nu::Real, x::Real)
    if x < 0 && !isinteger(nu)
        return besselj(nu, complex(x))
    end
    return besselj(nu, x)
end

function _jacpts_besselTaylor(t, z, a)
    #BESSELTAYLOR    Accurate evaluation of Bessel function J_A for asy2. (See [2].)
    # BESSELTAYLOR(T, Z, A) evaluates J_A(Z+T) by a Taylor series expansion about Z.
    npts = length(t)
    kmax = min(ceil(Int, abs(log(eps()) / log(norm(t, Inf)))), 30)
    H = [t[i]^k for k in 0:kmax, i in 1:npts]       # (kmax+1) x npts
    Bjk = [besselj(a + nu, z[i]) for i in 1:npts, nu in -kmax:kmax]
    # nck(k, l+1) = nchoosek(k, l)  (abs(pascal(floor(1.25*kmax), 1)) without row 1)
    AA = [Bjk[:, kmax+1] zeros(npts, kmax)]
    fact = 1.0
    for k in 1:kmax
        sgn = 1
        for l in 0:k
            AA[:, k+1] = AA[:, k+1] .+ sgn * Float64(binomial(k, l)) .* Bjk[:, kmax+2*l-k+1]
            sgn = -sgn
        end
        fact = k * fact
        AA[:, k+1] = AA[:, k+1] ./ 2^k ./ fact
    end
    Ja = zeros(npts)
    for k in 1:npts
        Ja[k] = dot(AA[k, :], H[:, k])
    end
    return Ja
end

function _jacpts_asy2_higherterms(alph, bet, theta, n)
    #ASY2_HIGHERTERMS   Higher-order terms for boundary asymptotic series.
    # Compute the higher order terms in asy2 boundary formula. See [2].

    # These constants are more useful than alph and bet:
    A = (0.25 - alph^2)
    B = (0.25 - bet^2)

    # For now, just work on half of the domain:
    c = max(maximum(theta), 0.5)

    # Use 10 Chebyshev modes on [0, c] (more if n is small)
    if n < 30
        N = ceil(Int, 40 - n)
    elseif n >= 30 && c > pi / 2 - 0.5
        N = 15
    else
        N = 10
    end
    Nm1 = N - 1

    # Scaled 2nd-kind Chebyshev points and barycentric weights:
    t = 0.5 * c .* (sin.(pi .* collect(-Nm1:2:Nm1) ./ (2 * Nm1)) .+ 1)
    v = [0.5; ones(Nm1)]
    v[2:2:end] .= -1
    v[end] = 0.5 * v[end]

    # The g's:
    g = A .* (cot.(t ./ 2) .- 2 ./ t) .- B .* tan.(t ./ 2)
    gp = A .* (2 ./ t .^ 2 .- 0.5 .* csc.(t ./ 2) .^ 2) .- 0.5 * (0.25 - bet^2) .* sec.(t ./ 2) .^ 2
    gpp = A .* (-4 ./ t .^ 3 .+ 0.25 .* sin.(t) .* csc.(t ./ 2) .^ 4) .- 4 * B .* sin.(t ./ 2) .^ 4 .* csc.(t) .^ 3
    g[1] = 0
    gp[1] = -A / 6 - 0.5 * B
    gpp[1] = 0

    # B0:
    B0 = 0.25 .* g ./ t
    B0p = 0.25 .* (gp ./ t .- g ./ t .^ 2)
    B0[1] = 0.25 * (-A / 6 - 0.5 * B)
    B0p[1] = 0

    # A1:
    A10 = alph * (A + 3 * B) / 24
    A1 = 0.125 .* gp .- (1 + 2 * alph) / 2 .* B0 .- g .^ 2 ./ 32 .- A10
    A1p = 0.125 .* gpp .- (1 + 2 * alph) / 2 .* B0p .- gp .* g ./ 16
    A1p_t = A1p ./ t
    A1p_t[1] = -A / 720 - A^2 / 576 - A * B / 96 - B^2 / 64 - B / 48 + alph * (A / 720 + B / 48)

    # Make f accurately: (Taylor series approx for small t)
    fcos = B ./ (2 .* cos.(t ./ 2)) .^ 2
    f = -A .* (1 / 12 .+ t .^ 2 ./ 240 .+ t .^ 4 ./ 6048 .+ t .^ 6 ./ 172800 .+ t .^ 8 ./ 5322240 .+
               691 .* t .^ 10 ./ 118879488000 .+ t .^ 12 ./ 5748019200 .+
               3617 .* t .^ 14 ./ 711374856192000 .+ 43867 .* t .^ 16 ./ 300534953951232000)
    idx = t .> 0.5
    ti = t[idx]
    f[idx] = A .* (1 ./ ti .^ 2 .- 1 ./ (2 .* sin.(ti ./ 2)) .^ 2)
    f = f .- fcos

    # Integrals for B1: (Note that N isn't large, so we don't need to be fancy).
    C = (chebcolloc2_cumsummat(N)::Matrix{Float64}) .* (0.5 * c)
    D = (chebcolloc2_diffmat(N)::Matrix{Float64}) .* (2 / c)
    I = (C * A1p_t)
    J = (C * (f .* A1))

    # B1:
    tB1 = -0.5 .* A1p .- (0.5 + alph) .* I .+ 0.5 .* J
    tB1[1] = 0
    B1 = tB1 ./ t
    B1[1] = A / 720 + A^2 / 576 + A * B / 96 + B^2 / 64 + B / 48 +
            alph * (A^2 / 576 + B^2 / 64 + A * B / 96) - alph^2 * (A / 720 + B / 48)

    # A2:
    K = C * (f .* tB1)
    A2 = 0.5 .* (D * tB1) .- (0.5 + alph) .* B1 .- 0.5 .* K
    A2 = A2 .- A2[1]

    # A2p:
    A2p = D * A2
    A2p = A2p .- A2p[1]
    A2p_t = A2p ./ t
    # Extrapolate point at t = 0:
    w = pi / 2 .- t[2:end]
    w[2:2:end] .= -w[2:2:end]
    w[end] = 0.5 * w[end]
    A2p_t[1] = sum(w .* A2p_t[2:end]) / sum(w)

    # B2:
    tB2 = -0.5 .* A2p .- (0.5 + alph) .* (C * A2p_t) .+ (0.5 .* C) * (f .* A2)
    B2 = tB2 ./ t
    B2[1] = sum(w .* B2[2:end]) / sum(w)

    # A3:
    K = C * (f .* tB2)
    A3 = 0.5 .* (D * tB2) .- (0.5 + alph) .* B2 .- 0.5 .* K
    A3 = A3 .- A3[1]

    # Make function for output
    tB1f = _jacpts_boundary_interp(tB1, t, v)
    A2f = _jacpts_boundary_interp(A2, t, v)
    tB2f = _jacpts_boundary_interp(tB2, t, v)
    A3f = _jacpts_boundary_interp(A3, t, v)
    return tB1f, A2f, tB2f, A3f
end

_jacpts_boundary_interp(values, nodes, weights) =
    theta -> _jacpts_boundary_interp(theta, values, nodes, weights)

function _jacpts_boundary_interp(theta::Vector, values, nodes, weights)
    T = promote_type(eltype(theta), eltype(values), eltype(weights), Float64)
    return bary(theta, values, nodes, weights)::Vector{T}
end

_jacpts_boundary_interp(theta, values, nodes, weights) = bary(theta, values, nodes, weights)

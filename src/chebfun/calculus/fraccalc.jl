# Ports of @chebfun/fracDiff.m, fracInt.m, arcLength.m, area.m, fred.m, volt.m

"""
    fracDiff(f::ChebFun, mu, type="RL")

Fractional derivative of order `mu` of a CHEBFUN `f` (on a single smooth
piece).  `type` is "RL" (Riemann-Liouville, default: integrate `n - mu` times
and then differentiate `n = ceil(mu)` times) or "Caputo" (differentiate
first).  For integer `mu` this is `diff(f, mu)`.  Also reached via
`diff(f, mu)` / `diff(f, mu, type)` with non-integer `mu`.
"""
function fracDiff(f::AbstractChebfun, mu, type = "RL")
    # Trivial case:
    n = ceil(mu)
    if n == mu
        return diff(f, Int(n))
    end

    if _calc_numel(f) > 0
        # Convert to a quasimatrix and loop over the columns:
        f = quasimatrix(f)
        cols = [_fracDiff_fracDiffcol(c, mu, type) for c in _calc_cols(f)]
        return f isa Quasimatrix ? Quasimatrix(cols) : cols[1]
    else
        return _fracDiff_fracDiffcol(f, mu, type)
    end
end

function _fracDiff_fracDiffcol(f, mu, type)
    # Error checking:
    if length(_calc_first(f).funs) > 1
        cheb_error("CHEBFUN:CHEBFUN:fracDiff:breakpoints",
                   "FRACDIFF does not currently support piecewise functions.")
    end
    n = Int(ceil(mu))
    if _calc_isstr(type) && _calc_str(type) == "caputo"
        f = diff(f, n)
        f = fracInt(f, n - mu)
    else
        f = fracInt(f, n - mu)
        f = diff(f, n)
    end
    return f
end

"""
    fracInt(f::ChebFun, mu)

Fractional integral of order `mu` (Riemann-Liouville) of a CHEBFUN on a
single smooth piece: `cumsum(f, floor(mu))` followed by the fractional part.
Also reached via `cumsum(f, mu)` with non-integer `mu`.
"""
function fracInt(f::AbstractChebfun, mu)
    # Error checking:
    if length(domain(f)) > 2
        cheb_error("CHEBFUN:CHEBFUN:fracInt:breakpoints",
                   "FRACINT does not currently support piecewise functions.")
    end

    # Integer part:
    mu_int = floor(mu)
    mu_frac = mu - mu_int
    if mu_int > 0
        f = cumsum(f, Int(mu_int))
        f = fracInt(f, mu_frac)
        return f
    elseif mu_frac == 0
        return f
    end

    # Array-valued case:
    m = numColumns(f)
    if m > 1
        fc = mat2cell(f)
        fc = [fracInt(fc[k], mu_frac) for k in 1:m]
        return _calc_first(fc[1]).isTransposed ? vcat(fc...) : hcat(fc...)
    end

    # Call FUN/FRACINT:
    f = copy(f)
    funs = copy(f.funs)
    funs[1] = fracInt(funs[1], mu_frac)
    f.funs = funs
    f.pointValues = chebfun_getValuesAtBreakpoints(f.funs, f.domain)
    return f
end

"""
    arcLength(f::ChebFun)
    arcLength(f, [a, b])  /  arcLength(f, a, b)

Arc length of the curve `y = f(x)` (real `f`: `integral sqrt(1 + f'^2)`) or of
the curve `f(t)` in the complex plane (complex `f`: `integral |f'|`) over the
domain of `f` or over `[a, b]`.  For array-valued `f`, one value per column.
"""
function arcLength(f::AbstractChebfun, a = nothing, b = nothing)
    # Trivial case:
    if _calc_isempty(f)
        return Float64[]
    end
    if b !== nothing
        dom = [a, b]
    elseif a !== nothing
        if maximum(size(a)) != 2
            cheb_error("CHEBFUN:CHEBFUN:arcLength:Input",
                       "The second argument must be a 1x2 vector.")
        end
        dom = a
    else
        F1 = _calc_first(f)
        dom = [F1.domain[1], F1.domain[end]]
    end

    # Compute the derivative of each fun (no delta functions):
    fPrime = copy(f)
    fPrime.funs = [diff(g) for g in f.funs]

    if isreal(f)
        g = sqrt(1 + fPrime .^ 2)
        out = sum(g, dom[1], dom[2])
    else
        out = sum(abs(fPrime), dom[1], dom[2])
    end

    if _calc_first(f).isTransposed
        out = transpose(out)
    end
    return out
end

"""
    area(f::ChebFun)  /  area(f, g)

Port of @chebfun/area.m (filled area plot).  Julia has no built-in AREA
plot, so this returns the data `(x, y)` that MATLAB passes to the built-in
AREA (from `plotData(f)` / `plotData(f, g)`, with NaN gaps filled).  An empty
`f` returns `nothing`.
"""
function area(f::AbstractChebfun, varargin...)
    if _calc_isempty(f)
        return nothing
    end
    if _calc_numel(f) > 1
        try
            f = quasi2cheb(f)
        catch
            cheb_error("CHEBFUN:CHEBFUN:area:quasi", "AREA() does not support quasimatrices.")
        end
    end
    if length(varargin) > 0 && varargin[1] isa AbstractChebfun
        g = varargin[1]
        if _calc_numel(g) > 1
            try
                g = quasi2cheb(g)
            catch
                cheb_error("CHEBFUN:CHEBFUN:area:quasi", "AREA() does not support quasimatrices.")
            end
        end
        data = plotData(f, g)
    else
        data = plotData(f)
    end

    x = copy(vec(data.xLine))
    y = copy(_calc_colmat(data.yLine))
    T = eltype(y)
    y = Matrix{T}(y)
    if isnan(x[1])
        x[1] = x[2]
        y[1, :] = y[2, :]
    end
    if isnan(x[end])
        x[end] = x[end-1]
        y[end, :] = y[end-1, :]
    end
    mask = findall(isnan, x)
    for m in mask
        y[m, :] = (y[m+1, :] .+ y[m-1, :]) ./ 2
        x[m] = x[m+1]
    end
    return x, y
end

"""
    F = fred(K, v)
    F = fred(K, v, onevar)

Fredholm integral operator: `F(x) = integral K(x, y) v(y) dy` over the domain
of the CHEBFUN `v`.  `K(x, y)` is a function of two scalars.  (The third
argument is accepted for compatibility and ignored.)  The arguments may be
given in either order.
"""
function fred(k, v, onevar = false)
    if k isa AbstractChebfun
        k, v = v, k
    end
    cols = _calc_cols(v)
    F = Vector{ChebFun}(undef, length(cols))
    for j in length(cols):-1:1
        F[j] = _fred_fred_col(k, cols[j], onevar)
    end
    return v isa Quasimatrix ? Quasimatrix(F) : F[1]
end

function _fred_fred_col(k, v, onevar)
    normv = norm(v)
    d = domain(v)
    int = x -> sum(chebfun(VecOp(y -> feval_mat(v, y) .* k.(x, y)), d,
                           "resampling", "on", "splitting", "on", "blowup", "off",
                           "vscale", normv))
    return chebfun(int, d, "sampleTest", false, "resampling", "on", "blowup", "off",
                   "vectorize", "vscale", normv)
end

"""
    F = volt(K, v)
    F = volt(K, v, onevar)

Volterra integral operator: `F(x) = integral_a^x K(x, y) v(y) dy` where `a`
is the left endpoint of the domain of the CHEBFUN `v`.  `K(x, y)` is a
function of two scalars.  (The third argument is accepted for compatibility
and ignored.)  The arguments may be given in either order.
"""
function volt(k, v, onevar = false)
    if k isa AbstractChebfun
        k, v = v, k
    end
    cols = _calc_cols(v)
    F = Vector{ChebFun}(undef, length(cols))
    for j in length(cols):-1:1
        F[j] = _volt_volt_col(k, cols[j], onevar)
    end
    return v isa Quasimatrix ? Quasimatrix(F) : F[1]
end

function _volt_volt_col(k, v, onevar)
    normv = norm(v)
    dom = domain(v)
    opt1 = ("resampling", "off", "splitting", "on", "blowup", "off", "vscale", normv)
    function int(x)
        if x == dom[1]
            return 0.0
        elseif x == dom[end]
            return sum(chebfun(VecOp(y -> feval_mat(v, y) .* k.(x, y)), dom, opt1...))
        else
            return sum(chebfun(VecOp(y -> feval_mat(v, y) .* k.(x, y)), [dom[dom .< x]; x], opt1...))
        end
    end
    # (MATLAB passes 'extrapolate', 1; `true` is the same flag as a Julia Bool.)
    return chebfun(int, dom, "blowup", "off", "vectorize", "vscale", normv, "extrapolate", true)
end

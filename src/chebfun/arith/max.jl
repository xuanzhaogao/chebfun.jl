# Port of @chebfun/minandmax.m, max.m, min.m, cummax.m, cummin.m.
#
# Julia API (DESIGN.md, section 2):
#   MATLAB y = max(f)            -> maximum(f)  (or max(f))
#   MATLAB [y, x] = max(f)       -> findmax(f)  -> (y, x)
#   MATLAB y = max(f, 'local')   -> max(f, "local")  (or maximum(f, "local"))
#   MATLAB [y, x] = max(f,'local') -> findmax(f, "local")
#   MATLAB h = max(f, g)         -> max(f, g)   (pointwise; g chebfun or scalar)
#   MATLAB h = max(f, [], dim)   -> max(f, nothing, dim)
#   MATLAB [y, x] = minandmax(f) -> minandmax(f) -> (y, x)
# Shapes: for a scalar-valued chebfun, max/min values and positions are
# numbers, minandmax gives length-2 vectors and 'local' gives vectors; for
# array-valued chebfuns and quasimatrices they are 1 x m, 2 x m and n x m
# matrices (one column per column of f), as in MATLAB.

# --------------------------------------------------------------- minandmax --

# Matrix-valued core of minandmax.m (global case): (y, x), 2 x numCols.
function _minandmax_global(f::AbstractChebfun)
    numCols = numColumns(f)
    if numCols > 1 || f isa Quasimatrix
        fc = f isa Quasimatrix ? f.columns : mat2cell(f)
        cols = [_minandmax_global(fc[k]) for k in eachindex(fc)]
        y = reduce(hcat, [c[1] for c in cols])
        x = reduce(hcat, [c[2] for c in cols])
        return y, x
    end
    f = f::ChebFun

    if !isreal(f)
        # Complex case: minandmax of abs(f).^2.
        realf = real(f)
        imagf = imag(f)
        g = plus(times(realf, realf), times(imagf, imagf))
        g = simplify(g)
        z, x = _minandmax_global(g)
        z = msqrt(z)
        y = _arith_fevalmat(f, vec(x))
        y = reshape(y, size(x))
        tol = 100 .* eps.(z)
        idx = abs.(abs.(y) .- z) .< tol
        if !all(idx)
            y = Matrix{ComplexF64}(y)
            x = Matrix{Float64}(x)
            # Evaluate to the left:
            yl = reshape(_arith_fevalmat(f, vec(x), "left"), size(x))
            idxl = .!idx .& (abs.(abs.(yl) .- z) .< tol)    # Take these values from the left.
            y[idxl] = yl[idxl]
            x[idxl] = x[idxl] .- eps.(x[idxl])                # Shift x left by a tiny amount.
            idx = idx .| idxl
            if !all(idx)
                # Evaluate to the right:
                yr = reshape(_arith_fevalmat(f, vec(x), "right"), size(x))
                idxr = .!idx .& (abs.(abs.(yr) .- z) .< tol)
                y[idxr] = yr[idxr]
                x[idxr] = x[idxr] .+ eps.(x[idxr])
                idx = idx .| idxr
                if !all(idx)
                    cheb_warn("CHEBFUN:CHEBFUN:minandmax:complexFail",
                              "Something has gone wrong in locating complex-valued min/max.")
                end
            end
        end
        return y, x
    end

    # Compute the min and max of each FUN:
    dom = f.domain
    nfuns = length(f.funs)
    yy = zeros(nfuns, 2)
    xx = zeros(nfuns, 2)
    for k in 1:nfuns
        yk, xk = minandmax(f.funs[k])
        yy[k, :] = vec(yk)
        xx[k, :] = vec(xk)
    end
    # Global minimum and maximum (and the first index attaining them):
    y = zeros(2)
    x = zeros(2)
    y[1], I1 = mfindmin(yy[:, 1])
    y[2], I2 = mfindmax(yy[:, 2])
    x[1] = xx[I1, 1]
    x[2] = xx[I2, 2]
    # Check the pointValues:
    pv = real.(f.pointValues[:, 1])
    ind = findall(pv .< y[1])
    if !isempty(ind)
        y[1], k = mfindmin(pv[ind])
        x[1] = dom[ind[k]]
    end
    ind = findall(pv .> y[2])
    if !isempty(ind)
        y[2], k = mfindmax(pv[ind])
        x[2] = dom[ind[k]]
    end
    return reshape(y, 2, 1), reshape(x, 2, 1)
end

# localMinAndMax: (y, x) n x numCols matrices (NaN padded).
function _minandmax_local(f::AbstractChebfun)
    # Find the local extrema (roots of the derivative, endpoints included):
    df = diff(f)
    df = _arith_map(dfk -> begin
                        dfk = copy(dfk)
                        pv = copy(dfk.pointValues)
                        pv[[1, size(pv, 1)], :] .= 0
                        dfk.pointValues = pv
                        dfk
                    end, df)
    x = roots(df)
    x = x isa AbstractVector ? reshape(collect(x), :, 1) : Matrix(x)
    y = zeros(size(x))
    for k in 1:size(x, 2)
        fk = f isa Quasimatrix ? f.columns[k] : f
        tmp = _arith_fevalmat(fk, x[:, k])
        y[:, k] = real.(tmp[:, f isa Quasimatrix ? 1 : k])
    end
    y[isnan.(x)] .= NaN
    return y, x
end

# Public shapes: scalar-valued -> vectors.
_minandmax_out(f, M::AbstractMatrix) =
    (size(M, 2) == 1 && !(f isa Quasimatrix)) ? vec(M) : M

"""
    y, x = minandmax(f)
    y, x = minandmax(f, "local")
    minandmax(f, nothing, dim)

Port of @chebfun/minandmax.m: the global minimum and maximum values `y`
(`y[1]` = min, `y[2]` = max) of the chebfun `f` and their positions `x`.
For array-valued chebfuns `y` and `x` are 2 x m matrices.  For complex `f`
the extrema of `abs(f)` are located.  With the flag `"local"`, all local
minima and maxima are returned (endpoints included).  If `dim` is not the
continuous dimension, the quasimatrix `[min(f, nothing, dim), max(f, nothing, dim)]`
is returned.
"""
function minandmax(f::AbstractChebfun, flag = nothing, dim = nothing)
    # Trivial empty case:
    if isempty(f)
        return Float64[], Float64[]
    end
    if dim !== nothing && dim != 1 + _arith_istrans(f)
        return Quasimatrix(ChebFun[min(f, nothing, dim), max(f, nothing, dim)])
    end
    if flag !== nothing && lowercase(String(flag)) == "local"
        y, x = _minandmax_local(f)
        return _minandmax_out(f, y), _minandmax_out(f, x)
    end
    y, x = _minandmax_global(f)
    return _minandmax_out(f, y), _minandmax_out(f, x)
end

# --------------------------------------------------------------- max / min --

# Allowed second arguments of findmax/maximum (flags, [] placeholder, or a
# chebfun/scalar for the pointwise max).
const _MaxFlag = Union{Nothing,AbstractString,Symbol,AbstractChebfun,Number}

# Shapes of global max/min results.
function _max_out(f, y::AbstractMatrix)
    (length(y) == 1 && !(f isa Quasimatrix)) && return y[1]
    return y
end

function _max_global(f, ismax::Bool)
    y, x = _minandmax_global(f)
    r = ismax ? 2 : 1
    return _max_out(f, y[r:r, :]), _max_out(f, x[r:r, :])
end

function _max_local(f, ismax::Bool)
    y, x = _minandmax_local(f)
    ends = f isa Quasimatrix ? f.columns[1].domain[[1, end]] : f.domain[[1, end]]
    fc = f isa Quasimatrix ? f.columns : mat2cell(f)
    y = Matrix{Float64}(y)
    x = Matrix{Float64}(x)
    for k in eachindex(fc)
        dfk = diff(fc[k])
        dfk2 = diff(dfk)
        d2 = vec(_arith_fevalmat(diff(fc[k], 2), x[:, k]))
        loc = ismax ? (d2 .< 0) : (d2 .> 0)
        dfk_ends = vec(_arith_fevalmat(dfk, ends))
        endptLoc = ismax ? (dfk_ends .* [1, -1] .< 0) : (dfk_ends .* [1, -1] .> 0)
        smallEndDer = abs.(dfk_ends) .< 1e3 * maximum(vscale(dfk)) * eps()
        if any(smallEndDer)
            d2e = vec(_arith_fevalmat(dfk2, ends[smallEndDer]))
            endptLoc[smallEndDer] = ismax ? (d2e .< 0) : (d2e .> 0)
        end
        loc[1] = endptLoc[1]
        loc[x[:, k] .== ends[2]] .= endptLoc[2]
        y[.!loc, k] .= NaN
        x[.!loc, k] .= NaN
        # Sort (NaNs last, as MATLAB):
        p = sortperm(x[:, k]; alg = MergeSort, lt = (a, b) -> isnan(b) ? !isnan(a) : (!isnan(a) && a < b))
        x[:, k] = x[p, k]
        y[:, k] = y[p, k]
    end
    keepx = .!vec(all(isnan.(x); dims = 2))
    keepy = .!vec(all(isnan.(y); dims = 2))
    x = x[keepx, :]
    y = y[keepy, :]
    return _minandmax_out(f, y), _minandmax_out(f, x)
end

# maxOfTwoChebfuns / minOfTwoChebfuns.
function _max_ofTwo(f, g, ismax::Bool)
    if isreal(f) && isreal(g)
        S = sign(minus(f, g))
    else
        S = sign(minus(abs(f), abs(g)))
    end
    H = mtimes(0.5, plus(S, 1))
    notH = mtimes(0.5, minus(1, S))       # ~H.
    h = ismax ? plus(times(H, f), times(notH, g)) : plus(times(notH, f), times(H, g))
    return simplify(h)
end

# max(f, [], dim) across the discrete dimension of a quasimatrix.
function _max_dim(f, ismax::Bool)
    fc = cheb2cell(f)
    y = ismax ? -floatmax(Float64) : floatmax(Float64)
    for k in eachindex(fc)
        y = _max_ofTwo(y, fc[k], ismax)
    end
    return merge(y)
end

for (fn, bfn, ffn, ismax, nm) in ((:max, :maximum, :findmax, true, "max"),
                                  (:min, :minimum, :findmin, false, "min"))
    @eval begin
        @doc $("""
            $(bfn)(f)              # MATLAB y = $(nm)(f)
            y, x = $(ffn)(f)       # MATLAB [y, x] = $(nm)(f)
            $(fn)(f, "local") / $(ffn)(f, "local")
            $(fn)(f, g)            # pointwise $(nm) of chebfuns/scalars
            $(fn)(f, nothing, dim)

        Port of @chebfun/$(nm).m.  The global $(nm)imum of a chebfun (of each
        column for array-valued chebfuns; for complex chebfuns the value with
        the $(ismax ? "largest" : "smallest") absolute value); all local
        $(nm)ima with the flag "local"; the pointwise $(nm)imum `h(x) = $(nm)(f(x), g(x))`
        of two chebfuns (or a chebfun and a scalar), computed as
        `H .* f + (1 - H) .* g` with `H` a sign function (breakpoints at the
        crossings); with `dim` different from the continuous dimension, the
        $(nm)imum across the columns of a quasimatrix.
        """)
        function $ffn(f::AbstractChebfun, flag::_MaxFlag = nothing, dim = nothing)
            if isempty(f)
                return Float64[], Float64[]
            end
            if dim !== nothing
                if !(dim == 1 || dim == 2)
                    cheb_error($("CHEBFUN:CHEBFUN:$(nm):badDim"),
                               $("DIM input to CHEBFUN $(uppercase(nm)) must be 1 or 2."))
                end
                if dim != 1 + _arith_istrans(f)
                    return _max_dim(f, $ismax), Float64[]
                end
            end
            if flag === nothing || (flag isa Union{AbstractString,Symbol} && String(flag) == "global")
                return _max_global(f, $ismax)
            elseif flag isa AbstractChebfun || _arith_isnum(flag)
                return _max_ofTwo(f, flag, $ismax), Float64[]
            elseif flag isa Union{AbstractString,Symbol} && String(flag) == "local"
                return _max_local(f, $ismax)
            end
            cheb_error($("CHEBFUN:CHEBFUN:$(nm):flag"), "Unrecognized flag.")
        end
        $bfn(f::AbstractChebfun, flag::_MaxFlag = nothing, dim = nothing) = $ffn(f, flag, dim)[1]
        function $fn(f::AbstractChebfun; nargout::Int = 1)
            out = $ffn(f)
            return nargout > 1 ? out : out[1]
        end
        function $fn(f::AbstractChebfun, flag::Union{AbstractString,Symbol,Nothing}, dim = nothing;
                     nargout::Int = 1)
            out = $ffn(f, flag, dim)
            return nargout > 1 ? out : out[1]
        end
        $fn(f::AbstractChebfun, g::AbstractChebfun) = isempty(f) ? f : _max_ofTwo(f, g, $ismax)
        $fn(f::AbstractChebfun, g::_CFNum) = isempty(f) ? f : _max_ofTwo(f, g, $ismax)
        $fn(g::_CFNum, f::AbstractChebfun) = isempty(f) ? f : _max_ofTwo(g, f, $ismax)
    end
end

# ------------------------------------------------------------ cummax/cummin --
"""
    cummax(f)

Port of @chebfun/cummax.m: the cumulative maximum `g(x) = max_{t <= x} f(t)`
of a scalar-valued chebfun.
"""
function cummax(f::AbstractChebfun)
    isempty(f) && return f
    rows, cols = size(f)
    if (rows == Inf && cols > 1) || (cols == Inf && rows > 1)
        cheb_error("CHEBFUN:CHEBFUN:cummax:quasi",
                   "CUMMAX does not currently support quasimatrices.")
    end
    rowChebfun = false
    if rows == 1
        rowChebfun = true
        f = adjoint(f)
    end
    # Compute the local maxima:
    fx, x = findmax(f, "local")
    fx = vec(fx)
    x = vec(x)
    # Keep only those maxima which are larger than all previous ones:
    xCum = [x[1]]
    fxCum = [fx[1]]
    for i in 2:length(fx)
        if fx[i] > fxCum[end]
            push!(fxCum, fx[i])
            push!(xCum, x[i])
        end
    end
    x = xCum
    fx = fxCum
    # Piece together the cumulative maximum:
    if x[1] > f.domain[1]
        fi = simplify(restrict(f, [f.domain[1], x[1]]))
        funs = collect(Fun, fi.funs)
    else
        funs = Fun[]
    end
    for i in 1:length(x)-1
        fi = max(simplify(restrict(f, [x[i], x[i+1]])), fx[i])
        append!(funs, fi.funs)
    end
    if x[end] < f.domain[end]
        fi = chebfun(fx[end], [x[end], f.domain[end]])
        append!(funs, fi.funs)
    end
    g = chebfun(funs)
    if rowChebfun
        g = adjoint(g)
    end
    return g
end

"""
    cummin(f)

Port of @chebfun/cummin.m: the cumulative minimum, `-cummax(-f)`.
"""
function cummin(f::AbstractChebfun)
    isempty(f) && return f
    rows, cols = size(f)
    if (rows == Inf && cols > 1) || (cols == Inf && rows > 1)
        cheb_error("CHEBFUN:CHEBFUN:cummin:quasi",
                   "CUMMIN does not currently support quasimatrices.")
    end
    return uminus(cummax(uminus(f)))
end

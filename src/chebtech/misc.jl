# Miscellaneous methods of @chebtech (ported from @chebtech/*.m): abs, sign,
# round, floor, fix, logical, any, not, and, or, real, imag, conj, is* tests,
# isequal, fliplr, flipud, (c)transpose, restrict, mat2cell, cell2mat,
# horzcat, extractColumns, assignColumns, coefficient conversions (chebcoeffs,
# legcoeffs, jaccoeffs, trigcoeffs, poly, polyfit, chebTcoeffs2chebUcoeffs),
# sample, normest, cancelExponents, dispData, plotData, plotregionData.

const _ARBITRARY_POINT = 0.1273881594

# Values at [-1; arbitraryPoint; 1], averaged per column (1 x m).
function _meanEndValues(f::ChebTech)
    fx = feval_mat(f, [-1.0, _ARBITRARY_POINT, 1.0])
    return sum(fx; dims = 1) ./ 3
end

"""
    abs(f::ChebTech, pref=nothing)

Port of @chebtech/abs.m: for real or purely imaginary `f` the absolute value
of the values (only valid if `f` has no roots in [-1, 1]); otherwise
`compose(f, abs)`.
"""
function abs(f::ChebTech, pref = nothing)
    if isreal(f) || isreal(im .* f.coeffs)
        values = abs.(coeffs2vals(typeof(f), f.coeffs))
        f = copy(f)
        f.coeffs = vals2coeffs(typeof(f), values)
        return f
    end
    return compose(f, abs, nothing, nothing, pref)
end

"""
    sign(f::ChebTech, pref=nothing)

Port of @chebtech/sign.m: the (constant) sign of a real `f` without roots, or
`f ./ abs(f)` for complex `f`.
"""
function sign(f::ChebTech, pref = nothing)
    if isreal(f)
        f = copy(f)
        f.coeffs = sign.(_meanEndValues(f))
        return f
    end
    pref = pref === nothing ? techPref(f) : copy(pref)
    pref.extrapolate = true
    return compose(f, x -> x / abs(x), nothing, nothing, pref)
end

"""Port of @chebtech/round.m (constant chebtech; MATLAB rounding)."""
function round(f::ChebTech)
    f = copy(f)
    f.coeffs = mround(_meanEndValues(f))
    return f
end
"""Port of @chebtech/floor.m (constant chebtech)."""
function floor(f::ChebTech)
    f = copy(f)
    f.coeffs = floor.(_meanEndValues(f))
    return f
end
"""Port of @chebtech/fix.m (constant chebtech)."""
function fix(f::ChebTech)
    f = copy(f)
    f.coeffs = fix(_meanEndValues(f))
    return f
end

# MATLAB any(A, 1) ignoring NaNs (column-wise, 1 x m).
_anycols(A::AbstractMatrix) = reshape([any(x -> x != 0 && !isnan(x), view(A, :, j)) for j in axes(A, 2)], 1, :)

"""Port of @chebtech/logical.m: `any` of the values of each column (constant)."""
function logical(f::ChebTech)
    values = coeffs2vals(typeof(f), f.coeffs)
    f = copy(f)
    f.coeffs = _anycols(values)
    return f
end

"""
    any(f::ChebTech, dim=1)

Port of @chebtech/any.m: `any(f)` tests the columns for being nonzero
(MATLAB `any(f.coeffs)`); `any(f, 2)` returns a chebtech.
"""
function any(f::ChebTech, dim::Integer = 1)
    if dim == 1
        c = f.coeffs
        isempty(c) && return false
        size(c, 1) == 1 && return any(x -> x != 0 && !isnan(x), c)
        return _anycols(c)
    elseif dim == 2
        a = copy(f)
        a.coeffs = any(x -> x != 0 && !isnan(x), feval_mat(f, [_ARBITRARY_POINT]))
        return a
    end
    cheb_error("CHEBFUN:CHEBTECH:any:dim", "DIM input must be 1 or 2.")
end

"""Port of @chebtech/not.m (`!f`): 1 where a column is identically zero."""
function not(f::ChebTech)
    f = copy(f)
    f.coeffs = .!_anycols(f.coeffs)
    return f
end
!(f::ChebTech) = not(f)

"""Port of @chebtech/and.m: logical AND of two constant (logical) chebtechs."""
function and(f::ChebTech, g::ChebTech)
    f = copy(f)
    f.coeffs = (feval_mat(f, [_ARBITRARY_POINT]) .!= 0) .& (feval_mat(g, [_ARBITRARY_POINT]) .!= 0)
    return f
end
"""Port of @chebtech/or.m: logical OR of two constant (logical) chebtechs."""
function or(f::ChebTech, g::ChebTech)
    f = copy(f)
    f.coeffs = (feval_mat(f, [_ARBITRARY_POINT]) .!= 0) .| (feval_mat(g, [_ARBITRARY_POINT]) .!= 0)
    return f
end
(&)(f::ChebTech, g::ChebTech) = and(f, g)
(|)(f::ChebTech, g::ChebTech) = or(f, g)

"""Port of @chebtech/real.m."""
function real(f::ChebTech)
    f = copy(f)
    f.coeffs = real.(f.coeffs)
    if !_anynz(f.coeffs)
        # Input was purely imaginary, so output a zero CHEBTECH:
        f = make(typeof(f), zeros(1, size(f.coeffs, 2)))
        f.ishappy = true
    end
    return f
end
"""Port of @chebtech/imag.m."""
function imag(f::ChebTech)
    f = copy(f)
    f.coeffs = imag.(f.coeffs)
    if !_anynz(f.coeffs)
        # Input was real, so output a zero CHEBTECH:
        f = make(typeof(f), zeros(1, size(f.coeffs, 2)))
        f.ishappy = true
    end
    return f
end
"""Port of @chebtech/conj.m."""
function conj(f::ChebTech)
    f = copy(f)
    f.coeffs = conj.(f.coeffs)
    return f
end

"""Port of @chebtech/isreal.m."""
isreal(f::ChebTech) = isreal(f.coeffs)
"""Port of @chebtech/isfinite.m (true if all coefficients are finite)."""
isfinite(f::ChebTech) = all(isfinite, f.coeffs)
"""Port of @chebtech/isinf.m (true if any coefficient is infinite)."""
isinf(f::ChebTech) = any(isinf, f.coeffs)
"""Port of @chebtech/isnan.m (true if any coefficient is NaN)."""
isnan(f::ChebTech) = any(isnan, f.coeffs)

"""
    iszero(f::ChebTech)

Port of @chebtech/iszero.m: true for each identically zero column (NaN
columns are not zero).  Returns a Bool for a scalar-valued `f` and a
1 x m Bool matrix otherwise.
"""
function iszero(f::ChebTech)
    c = f.coeffs
    # (MATLAB's any ignores NaN entries.)
    out = .!_anycols(c)
    if any(out)
        out = out .& .!reshape([any(isnan, view(c, :, j)) for j in axes(c, 2)], 1, :)
    end
    return length(out) == 1 ? out[1] : out
end

"""Port of @chebtech/isequal.m: equal coefficient matrices."""
isequal(f::ChebTech, g::ChebTech) = size(f.coeffs) == size(g.coeffs) && all(f.coeffs .== g.coeffs)

"""Port of @chebtech/fliplr.m: reverse the order of the columns."""
function fliplr(f::ChebTech)
    f = copy(f)
    f.coeffs = reverse(f.coeffs; dims = 2)
    return f
end
"""Port of @chebtech/flipud.m: `f(-x)`."""
function flipud(f::ChebTech)
    f = copy(f)
    c = copy(f.coeffs)
    c[2:2:end, :] = -c[2:2:end, :]
    f.coeffs = c
    return f
end

"""Port of @chebtech/ctranspose.m (not possible)."""
adjoint(f::ChebTech) = cheb_error("CHEBFUN:CHEBTECH:ctranspose:notPossible",
                                  "CHEBTECH objects are not transposable.")
ctranspose(f::ChebTech) = adjoint(f)
"""Port of @chebtech/transpose.m (not possible)."""
transpose(f::ChebTech) = cheb_error("CHEBFUN:CHEBTECH:transpose:notPossible",
                                    "CHEBTECH objects are not transposable.")

"""
    restrict(f::ChebTech, s)

Port of @chebtech/restrict.m: restrict `f` to the subinterval `[s[1], s[2]]`
of [-1, 1] (rescaled to [-1, 1]).  If `s` has more than two entries the
result is a Vector of chebtechs, one per subinterval.
"""
function restrict(f::ChebTech, s)
    isempty(f) && return f
    s = float.(vec(collect(s)))
    if s[1] < -1 || s[end] > 1 || any(Base.diff(s) .<= 0)
        cheb_error("CHEBFUN:CHEBTECH:restrict:badInterval", "Not a valid interval.")
    elseif length(s) == 2 && s == [-1.0, 1.0]
        return f
    end
    n, m = size(f)
    numInts = length(s) - 1
    x = chebpts(typeof(f), n)                                   # old grid
    y = 0.5 .* ([1 .- x 1 .+ x] * [transpose(s[1:end-1]); transpose(s[2:end])])  # new grid
    values = feval(f, y)                                        # new values
    values = reshape(values, n, :)
    if m > 1
        numCols = m * numInts
        index = vec(permutedims(reshape(1:numCols, numInts, m)))
        values = values[:, index]
    end
    f = copy(f)
    f.coeffs = vals2coeffs(typeof(f), values)
    if numInts > 1
        return mat2cell(f, fill(m, numInts))
    end
    return f
end

"""
    g = mat2cell(f::ChebTech, M, N)

Port of @chebtech/mat2cell.m: split the columns of `f` into a Vector of
chebtechs with `N[k]` columns each (`M` must be 1).  `mat2cell(f)` splits
into single columns, `mat2cell(f, N)` is `mat2cell(f, 1, N)`.
"""
function mat2cell(f::ChebTech, M = nothing, N = nothing)
    isempty(f) && return f
    n, m = size(f.coeffs)
    if M === nothing && N === nothing
        M = 1
        N = ones(Int, m)
    elseif N === nothing
        N = M
        M = 1
    end
    if !(M isa Number) || M != 1
        cheb_error("CHEBFUN:CHEBTECH:mat2cell:size",
                   "Input arguments M and N must sum to each dimension of the" *
                   " input matrix size, [1,$(size(f.coeffs, 2))].")
    end
    N = vec(collect(N))
    if sum(N) != m
        cheb_error("CHEBFUN:CHEBTECH:mat2cell:size",
                   "Input arguments M and N must sum to each dimension of the" *
                   " input matrix size, [1,$(size(f.coeffs, 2))].")
    end
    g = Vector{typeof(f)}(undef, length(N))
    j0 = 0
    for k in eachindex(N)
        gk = make(typeof(f))
        gk.ishappy = f.ishappy
        gk.coeffs = f.coeffs[:, j0+1:j0+N[k]]
        g[k] = gk
        j0 += N[k]
    end
    return g
end

"""
    g = cell2mat(f::AbstractVector{<:ChebTech})

Port of @chebtech/cell2mat.m: concatenate the columns of an array of
chebtechs into one array-valued chebtech.
"""
cell2mat(f::ChebTech) = f
function cell2mat(f::AbstractVector{<:ChebTech})
    length(f) == 1 && return f[1]
    isempty(f) && return f
    lengths = [size(fk.coeffs, 1) for fk in f]
    maxlength = maximum(lengths)
    if minimum(lengths) != maxlength
        f = [prolong(fk, maxlength) for fk in f]
    end
    g = make(typeof(f[1]))
    g.ishappy = all(fk.ishappy for fk in f)
    g.coeffs = reduce(hcat, [fk.coeffs for fk in f])
    return g
end

"""
    horzcat(f, g, ...)  /  [f g ...]

Port of @chebtech/horzcat.m: concatenate chebtechs into an array-valued
chebtech (empty arguments are ignored; `ishappy` is that of the first).
"""
function horzcat(varargin...)
    empties = [isempty(f) for f in varargin]
    if all(empties)
        return varargin[1]
    end
    args = [f for (f, e) in zip(varargin, empties) if !e]
    if !all(f -> f isa ChebTech, args)
        cheb_error("CHEBFUN:CHEBTECH:horzcat:typeMismatch",
                   "Incompatible concatenation. Ensure discretizations are of the same type.")
    end
    n = maximum(length.(args))
    F = [prolong(f, n) for f in args]
    out = copy(args[1])
    out.coeffs = reduce(hcat, [f.coeffs for f in F])
    return out
end
hcat(f::ChebTech, fs::ChebTech...) = horzcat(f, fs...)

"""Port of @chebtech/extractColumns.m: the columns `colIdx` of `f`."""
function extractColumns(f::ChebTech, colIdx)
    f = copy(f)
    f.coeffs = f.coeffs[:, colIdx isa Integer ? (colIdx:colIdx) : colIdx]
    return f
end

"""
    h = assignColumns(f, colIdx, g)

Port of @chebtech/assignColumns.m: replace the columns `colIdx` of `f` by the
columns of `g` (or delete them if `g` is empty / `nothing`).
"""
function assignColumns(f::ChebTech, colIdx, g)
    cols = colIdx isa Integer ? [colIdx] : vec(collect(colIdx))
    if g === nothing || isempty(g)
        h = copy(f)
        keep = setdiff(1:size(f.coeffs, 2), cols)
        h.coeffs = f.coeffs[:, keep]
        return h
    end
    if length(f) > length(g)
        g = prolong(g, length(f))
    elseif length(g) > length(f)
        f = prolong(f, length(g))
    end
    h = copy(f)
    T = promote_type(eltype(f.coeffs), eltype(g.coeffs))
    c = Matrix{T}(f.coeffs)
    c[:, cols] = g.coeffs
    h.coeffs = c
    h.ishappy = f.ishappy && g.ishappy
    return h
end

"""
    chebcoeffs(f::ChebTech, N=length(f), kind=1)

Port of @chebtech/chebcoeffs.m: the first `N` Chebyshev coefficients of the
first (`kind=1`) or second (`kind=2`) kind.
"""
function chebcoeffs(f::ChebTech, N = nothing, kind = nothing)
    givenN = N !== nothing
    if N === nothing || _isemptyval(N)
        N = length(f)
    end
    if kind === nothing || _isemptyval(kind)
        kind = 1
    end
    if kind == 1
        out = f.coeffs
        if givenN
            s1, s2 = size(out)
            out = [out; zeros(eltype(out), max(N - s1, 0), s2)]   # Pad.
            out = out[1:N, :]                                    # Truncate.
        end
        return out
    elseif kind == 2
        out = chebTcoeffs2chebUcoeffs(chebcoeffs(f, N + 2, 1))
        return out[1:N, :]
    end
    cheb_error("CHEBFUN:CHEBTECH:chebcoeffs:badKind", "'kind' input must be 1 or 2.")
end

"""
    cU = chebTcoeffs2chebUcoeffs(cT)

Port of the static method `chebtech.chebTcoeffs2chebUcoeffs`: convert
Chebyshev-T coefficients to Chebyshev-U coefficients (columnwise).
"""
function chebTcoeffs2chebUcoeffs(cT)
    isempty(cT) && return zeros(0, 0)
    isvec = cT isa AbstractVector
    cT = floatmat(cT)
    nCols = size(cT, 2)
    cU = [cT; zeros(2, nCols)]
    cU[1, :] = 2 .* cT[1, :]
    cU = 0.5 .* [cU[1:end-2, :] .- cU[3:end, :]; cU[end-1:end, :]]
    cU = cU[1:end-2, :]
    return isvec ? vec(cU) : cU
end
chebtech_chebTcoeffs2chebUcoeffs(cT) = chebTcoeffs2chebUcoeffs(cT)
chebtech_clenshaw(x, c) = clenshaw(x, c)
chebtech_techPref(args...) = techPref(ChebTech, args...)

"""
    legcoeffs(f::ChebTech, n=length(f))

Port of @chebtech/legcoeffs.m: Legendre coefficients (via `cheb2leg`).
"""
function legcoeffs(f::ChebTech, n = nothing)
    b = cheb2leg(f.coeffs)
    b = b isa AbstractVector ? reshape(b, :, 1) : b
    if n !== nothing
        s1, s2 = size(b)
        if s1 > n
            b = b[1:n, :]
        else
            b = [b; zeros(eltype(b), n - s1, s2)]
        end
    end
    return b
end

"""
    jaccoeffs(f::ChebTech, n, alp, bet)  /  jaccoeffs(f, alp, bet)

Port of @chebtech/jaccoeffs.m: Jacobi coefficients (via `cheb2jac`).
"""
function jaccoeffs(f::ChebTech, n, alp, bet = nothing)
    if bet === nothing
        bet = alp
        alp = n
        n = length(f)
    end
    c = cheb2jac(f.coeffs, alp, bet)
    c = c isa AbstractVector ? reshape(c, :, 1) : c
    s1, s2 = size(c)
    if s1 > n
        c = c[1:n, :]
    else
        c = [c; zeros(eltype(c), n - s1, s2)]
    end
    return c
end

"""
    trigcoeffs(f::ChebTech, N=length(f))

Port of @chebtech/trigcoeffs.m: the `N` trigonometric (Fourier) coefficients
of `f` on [-1, 1], modes -(N-1)/2:(N-1)/2 (N odd) or -N/2:N/2-1 (N even).
"""
function trigcoeffs(f::ChebTech, N = length(f))
    if N === nothing || _isemptyval(N) || N <= 0
        return zeros(0, 0)
    end
    numCols = size(f, 2)
    out = zeros(ComplexF64, N, numCols)
    modes = isodd(N) ? (-(N - 1)/2:(N-1)/2) : (-N/2:N/2-1)
    coeffsIndex = 1
    for k in modes
        F = make(typeof(f), x -> exp(-im * pi * k * x))
        out[coeffsIndex, :] = 0.5 .* vec(sum(times(F, f)))
        coeffsIndex += 1
    end
    return narrowreal(out)
end

"""
    out = poly(f::ChebTech)

Port of @chebtech/poly.m: monomial coefficients of `f` (highest degree
first); for array-valued `f` an m x n matrix, one row per column.
"""
function poly(f::ChebTech)
    isempty(f) && return zeros(0, 0)
    coeffs = flipud(f.coeffs)
    n, m = size(coeffs)
    if n == 1
        return coeffs
    elseif n == 2
        return transpose(coeffs) |> Matrix
    end
    T = eltype(coeffs)
    tn = zeros(m, n)
    tnold1 = copy(tn); tnold1[:, 2] .= 1
    tnold2 = copy(tn); tnold2[:, 1] .= 1
    zer = zeros(m, 1)
    coeffs = Matrix(transpose(coeffs))
    out = zeros(T, m, n)
    out[:, 1:2] = [zer coeffs[:, end] .* tnold2[:, 1]] .+ coeffs[:, end-1] .* tnold1[:, [2, 1]]
    for k in 3:n
        tn[:, 1:k] = [zer 2 .* tnold1[:, 1:k-1]] .- [tnold2[:, 1:k-2] zer zer]
        out[:, 1:k] = coeffs[:, end-k+1] .* tn[:, k:-1:1] .+ [zer out[:, 1:k-1]]
        tnold2 = copy(tnold1)
        tnold1 = copy(tn)
    end
    return narrowreal(out)
end

"""
    polyfit(f::ChebTech, n)

Port of @chebtech/polyfit.m (least-squares polynomial fit via Legendre
coefficients; scalar-valued only).
"""
function polyfit(f::ChebTech, n::Integer)
    if size(f, 2) > 1
        cheb_error("CHEBFUN:CHEBTECH:polyfit:polyfit",
                   "Array-valued CHEBTECH objects are not supported by POLYFIT().")
    end
    if n <= length(f)
        c_cheb = f.coeffs
        c_leg = vec(cheb2leg(c_cheb))
        c_leg = c_leg[(end-n+1):end]
        c_cheb = leg2cheb(c_leg)
        f = copy(f)
        f.coeffs = c_cheb
    end
    return f
end

"""Port of @chebtech/cancelExponents.m (no exponents: returns `f`)."""
cancelExponents(f::ChebTech) = f

"""
    values = sample(f::ChebTech, n=length(f))
    values, points = sample(f, n; nargout=2)

Port of @chebtech/sample.m: values of `f` on an `n`-point Chebyshev grid
(via aliasing of the coefficients).
"""
function sample(f::ChebTech, n = length(f); nargout::Int = 1)
    T = typeof(f)
    values = coeffs2vals(T, alias(T, f.coeffs, n))
    nargout <= 1 && return values
    return values, chebpts(T, n)
end

"""Port of @chebtech/normest.m: estimate of the infinity norm (`max(vscale(f))`)."""
normest(f::ChebTech) = mmaximum(vec([vscale(f);]))

"""Port of @chebtech/dispData.m (no extra display data)."""
dispData(f::ChebTech) = nothing

"""
    data = plotData(f, g=nothing, h=nothing)

Port of @chebtech/plotData.m: the data (an MStruct with xLine, yLine,
xPoints, yPoints, xLim, yLim, ...) used for plotting `f` (or `g` against
`f`, or a 3D curve).  The drawing itself is done in the plotting component.
"""
function plotData(f::ChebTech, g = nothing, h = nothing)
    lens = [length(f)]
    g isa ChebTech && push!(lens, length(g))
    h isa ChebTech && push!(lens, length(h))
    len = maximum(lens)
    npts = min(max(501, Int(mround(4 * pi * len))), techPref(ChebTech).maxLength)
    T = typeof(f)
    data = MStruct(xLine = zeros(0, 0), yLine = zeros(0, 0), xPoints = zeros(0, 0),
                   yPoints = zeros(0, 0), xLim = zeros(0, 0), yLim = zeros(0, 0),
                   defaultXLim = 1, defaultYLim = 1)
    if g === nothing || (g isa AbstractArray && isempty(g))
        data.xLine = chebpts(T, npts)
        data.yLine = get(prolong(f, npts), :values)
        data.xPoints = points(f)
        data.yPoints = coeffs2vals(T, f.coeffs)
        data.yLim = [mminimum(vec(real.(data.yLine))), mmaximum(vec(real.(data.yLine)))]
        data.xLim = [-1.0, 1.0]
    elseif g isa ChebTech
        data.fGrid = MStruct(xLine = chebpts(T, npts), xPoints = chebpts(T, len))
        data.gGrid = MStruct(xLine = chebpts(typeof(g), npts), xPoints = chebpts(typeof(g), len))
        data.xLine = get(prolong(f, npts), :values)
        data.yLine = get(prolong(g, npts), :values)
        data.xPoints = get(prolong(f, len), :values)
        data.yPoints = get(prolong(g, len), :values)
        xdata = [get(f, :lval); data.xLine; get(f, :rval)]
        data.xLim = [mminimum(vec(real.(xdata))), mmaximum(vec(real.(xdata)))]
        ydata = [get(g, :lval); data.yLine; get(g, :rval)]
        data.yLim = [mminimum(vec(real.(ydata))), mmaximum(vec(real.(ydata)))]
        if h isa ChebTech
            data.hGrid = MStruct(xLine = chebpts(typeof(h), npts), xPoints = chebpts(typeof(h), len))
            data.zLine = get(prolong(h, npts), :values)
            data.zPoints = get(prolong(h, len), :values)
        end
    else
        cheb_error("CHEBFUN:CHEBTECH:plotData:dataType", "Invalid data types.")
    end
    return data
end

"""
    data = plotregionData(u, userEps=eps, numpts=500)

Port of @chebtech/plotregionData.m: the Chebyshev ellipse of analyticity
implied by the length of `u` (fields boundary, xlim, ylim, auxiliary).
"""
function plotregionData(u::ChebTech, userEps = eps(), numpts::Integer = 500)
    u = simplify(u)
    c = exp.(2 * pi * im .* linspace(0, 1, numpts))
    rho = mexp(abs(mlog(userEps)) / length(u))
    data = MStruct()
    data.boundary = 0.5 .* (rho .* c .+ 1 ./ (rho .* c))
    a = rho + 1 / rho
    b = rho - 1 / rho
    data.xlim = [-1.1 * a, 1.1 * a]
    data.ylim = [-1.1 * b, 1.1 * b]
    data.auxiliary = zeros(0, 0)
    return data
end

# Roots, extrema, coefficient conversions, column manipulation, unsupported
# operations and plot data of @trigtech.
# (Ported from @trigtech/{roots,minandmax,max,min,chebcoeffs,trigcoeffs,
#  legcoeffs,jaccoeffs,poly,truncCoeffs,mat2cell,cell2mat,horzcat,
#  assignColumns,extractColumns,fliplr,flipud,domainCheck,conv,fracInt,
#  transpose,ctranspose,dispData,plotData,plotregionData}.m)

"""A chebtech1 interpolant of f (used by roots, minandmax, chebcoeffs)."""
_tt_tochebtech1(f::TrigTech) = chebtech1(VecOp(x -> _tt_fevalmat(f, x)))

# ----------------------------------------------------------------- roots -----

"""Port of MATLAB's polynomial `roots(c)` (companion matrix eigenvalues);
`c` in descending powers."""
function _tt_mroots(c::AbstractVector)
    c = collect(c)
    n = length(c)
    inz = findall(!iszero, c)
    isempty(inz) && return zeros(eltype(float(c)), 0)
    nnz = length(inz)
    c = c[inz[1]:inz[nnz]]
    r = zeros(eltype(float(c)), n - inz[nnz])
    d = c[2:end] ./ c[1]
    while any(isinf, d)
        c = c[2:end]
        d = c[2:end] ./ c[1]
    end
    n = length(c)
    if n > 1
        a = diagm(-1 => ones(eltype(d), n - 2))
        a = Matrix{eltype(d)}(a)
        if size(a, 1) == 0
            a = zeros(eltype(d), n - 1, n - 1)
        end
        a[1, :] = -d
        r = [r; eigvals(a)]
    end
    return r
end

"""
    roots(f::TrigTech, args...)

Port of @trigtech/roots.m.  By default the real roots in [-1, 1] are computed
from a chebtech1 interpolant of f.  `roots(f, "complex", 1)` (or `"all", 1`)
computes all roots via the roots of the polynomial in z = exp(i*pi*x)
(`"complex"` also prunes roots far from the real axis).
"""
function roots(f::TrigTech, varargin...)
    isempty(f) && return Float64[]
    useMatlabsRootsCommand = false
    pruneRoots = false
    if length(varargin) >= 1
        if varargin[1] isa MStruct
            rootsPref = varargin[1]
            useMatlabsRootsCommand = _tt_true(rootsPref.all)
            pruneRoots = _tt_true(rootsPref.prune)
        else
            j = 1
            while j <= length(varargin)
                a = varargin[j]
                s = a isa Union{AbstractString,Symbol} ? lowercase(String(a)) : ""
                if s == "complex"
                    useMatlabsRootsCommand = _tt_true(varargin[j+1])
                    pruneRoots = true
                    break
                elseif s == "all"
                    useMatlabsRootsCommand = _tt_true(varargin[j+1])
                    break
                end
                j += 2
            end
        end
    end

    if useMatlabsRootsCommand
        numCols = size(f.coeffs, 2)
        r = Vector{Vector{ComplexF64}}(undef, numCols)
        for j in 1:numCols
            fj = simplify(extractColumns(f, j))
            rTemp = _tt_mroots(fj.coeffs[end:-1:1, 1])
            rTemp = complex(-0.0, -1.0) / pi .* log.(complex.(rTemp))
            if pruneRoots
                N = ceil(Int, length(fj.coeffs) / 2) - 1
                a = 1 / N / pi * mlog(4 / (10 * eps()) + 1)
                rTemp = rTemp[abs.(imag.(rTemp)) .<= a]
            end
            r[j] = rTemp
        end
        mlr = maximum(length.(r))
        out = fill(complex(NaN), mlr, numCols)
        for j in 1:numCols
            out[1:length(r[j]), j] = r[j]
        end
        out = narrowreal(out)
        return numCols == 1 ? vec(out) : out
    end
    g = _tt_tochebtech1(f)
    return roots(g, varargin...)
end

# ---------------------------------------------------------------- extrema ----

"""
    vals, pos = minandmax(f::TrigTech)

Port of @trigtech/minandmax.m (via a chebtech1 interpolant): 2 x m matrices
with the minimum (row 1) and maximum (row 2) values and positions.
"""
minandmax(f::TrigTech, args...) = minandmax(_tt_tochebtech1(f), args...)

"""MATLAB `max(f)` for a TRIGTECH: the 1 x m row of maxima."""
Base.maximum(f::TrigTech) = findmax(f)[1]
"""MATLAB `[y, x] = max(f)` for a TRIGTECH (port of @trigtech/max.m)."""
function Base.findmax(f::TrigTech)
    vals, pos = minandmax(f)
    return vals[2:2, :], pos[2:2, :]
end
"""MATLAB `min(f)` for a TRIGTECH: the 1 x m row of minima."""
Base.minimum(f::TrigTech) = findmin(f)[1]
"""MATLAB `[y, x] = min(f)` for a TRIGTECH (port of @trigtech/min.m)."""
function Base.findmin(f::TrigTech)
    vals, pos = minandmax(f)
    return vals[1:1, :], pos[1:1, :]
end

# ---------------------------------------------------------- coefficients -----

"""
    chebcoeffs(f::TrigTech, N, kind=1)

Port of @trigtech/chebcoeffs.m: the first N Chebyshev coefficients (of the
first or second kind) of f, computed from a chebtech1 interpolant.
"""
function chebcoeffs(f::TrigTech, N = nothing, kind = nothing)
    if _isemptyval(N)
        cheb_error("CHEBFUN:TRIGTECH:chebcoeffs:input",
                   "F does not have a finite Chebyshev series. Please input N.")
    end
    kind = _isemptyval(kind) ? 1 : kind
    N <= 0 && return Float64[]
    return chebcoeffs(_tt_tochebtech1(f), N, kind)
end

"""
    trigcoeffs(f::TrigTech, N=length(f))

Port of @trigtech/trigcoeffs.m: the N trigonometric (complex exponential)
coefficients of f, from the most negative wave number.
"""
function trigcoeffs(f::TrigTech, N = nothing)
    N = N === nothing ? length(f) : N
    (_isemptyval(N) || N <= 0) && return Float64[]
    c = f.coeffs
    numCoeffs, numCols = size(c)
    fIsEven = iseven(numCoeffs)
    NisEven = iseven(N)
    if numCoeffs < N
        k = cld(N - numCoeffs, 2)
        c = [zeros(eltype(c), k, numCols); c; zeros(eltype(c), k, numCols)]
    end
    numCoeffs = size(c, 1)
    constIndex = fIsEven ? numCoeffs ÷ 2 + 1 : (numCoeffs + 1) ÷ 2
    if NisEven
        id = (constIndex-N÷2):(constIndex+(N÷2-1))
        out = c[id, :]
        if id[end] < numCoeffs
            out[1, :] = out[1, :] .+ c[id[end]+1, :]
        end
    else
        id = (constIndex-(N-1)÷2):(constIndex+(N-1)÷2)
        out = c[id, :]
    end
    return out
end

"""Port of @trigtech/legcoeffs.m (not supported)."""
legcoeffs(f::TrigTech, args...) =
    cheb_error("CHEBFUN:TRIGTECH:legcoeffs:nosupport", "LEGCOEFFS does not support TRIGTECH objects.")
"""Port of @trigtech/jaccoeffs.m (not supported)."""
jaccoeffs(f::TrigTech, args...) =
    cheb_error("CHEBFUN:TRIGTECH:jaccoeffs:nosupport", "JACCOEFFS does not support TRIGTECH objects.")

"""Port of @trigtech/poly.m: the coefficients as an m x n matrix (f.coeffs.')."""
function poly(f::TrigTech)
    isempty(f) && return Float64[]
    return permutedims(f.coeffs)
end

"""Port of @trigtech/truncCoeffs.m: the coefficients of wave numbers -n..n
(first column)."""
function truncCoeffs(f::TrigTech, n::Integer)
    c = f.coeffs
    N = maximum(size(c))
    N <= 2n + 1 && return c
    k = isodd(N) ? (N + 1) ÷ 2 : N ÷ 2 + 1
    return [c[k-n:k-1]; c[k:k+n]]
end

# ------------------------------------------------------- column handling -----

"""Port of @trigtech/extractColumns.m."""
function extractColumns(f::TrigTech, colIdx)
    f = copy(f)
    idx = colIdx isa Integer ? (colIdx:colIdx) : colIdx
    f.values = f.values[:, idx]
    f.coeffs = f.coeffs[:, idx]
    f.isReal = f.isReal[idx]
    return f
end

"""
    assignColumns(f::TrigTech, colIdx, g)

Port of @trigtech/assignColumns.m: replace the columns `colIdx` of f by g
(or delete them if g is empty / `nothing`).
"""
function assignColumns(f::TrigTech, colIdx, g)
    idx = colIdx isa Integer ? [colIdx] : collect(colIdx)
    if _tt_isemptyarg(g)
        h = copy(f)
        if eltype(idx) == Bool
            keep = .!idx
        else
            keep = setdiff(1:size(f.values, 2), idx)
        end
        h.values = f.values[:, keep]
        h.coeffs = f.coeffs[:, keep]
        h.isReal = f.isReal[keep]
        return h
    end
    if length(f) > length(g)
        g = prolong(g, length(f))
    elseif length(g) > length(f)
        f = prolong(f, length(g))
    end
    h = copy(f)
    TV = promote_type(eltype(f.values), eltype(g.values))
    TC = promote_type(eltype(f.coeffs), eltype(g.coeffs))
    V = Matrix{TV}(f.values)
    C = Matrix{TC}(f.coeffs)
    V[:, idx] = g.values
    C[:, idx] = g.coeffs
    h.values = V
    h.coeffs = C
    h.ishappy = f.ishappy && g.ishappy
    isR = copy(f.isReal)
    isR[idx] = g.isReal
    h.isReal = isR
    return h
end

"""
    mat2cell(f::TrigTech, M, N)

Port of @trigtech/mat2cell.m: split the columns of f into a vector of
TRIGTECH objects with N[k] columns each (M must be 1).
"""
function mat2cell(f::TrigTech, M = nothing, N = nothing)
    isempty(f) && return f
    n, m = size(f.values)
    if M === nothing && N === nothing
        M = 1
        N = ones(Int, m)
    elseif N === nothing
        N = M
        M = 1
    end
    if !(M isa Number) || M != 1
        cheb_error("CHEBFUN:TRIGTECH:mat2cell:size",
                   "Input arguments M and N must sum to each dimension of the input matrix size, [1,$(size(f.values, 2))].")
    end
    N = collect(vec([N;]))
    sum(N) == m || cheb_error("MATLAB:mat2cell:DimensionMismatch",
                              "Input arguments must sum to each dimension of the input matrix size.")
    g = Vector{TrigTech}(undef, length(N))
    start = 1
    for k in eachindex(N)
        cols = start:(start+N[k]-1)
        gk = TrigTech()
        gk.ishappy = f.ishappy
        gk.values = f.values[:, cols]
        gk.coeffs = f.coeffs[:, cols]
        gk.isReal = f.isReal[cols]
        g[k] = gk
        start += N[k]
    end
    return g
end

"""
    cell2mat(F)

Port of @trigtech/cell2mat.m: concatenate the columns of a vector of
TRIGTECH objects into one array-valued TRIGTECH.
"""
cell2mat(f::TrigTech) = f
function cell2mat(f::AbstractVector{<:TrigTech})
    (isempty(f) || length(f) == 1) && return isempty(f) ? TrigTech() : f[1]
    lengths = [size(fk.values, 1) for fk in f]
    maxlength = maximum(lengths)
    if minimum(lengths) != maxlength
        f = [prolong(fk, maxlength) for fk in f]
    end
    g = TrigTech()
    g.ishappy = minimum([fk.ishappy for fk in f])
    g.values = reduce(hcat, [fk.values for fk in f])
    g.coeffs = reduce(hcat, [fk.coeffs for fk in f])
    g.isReal = reduce(vcat, [fk.isReal for fk in f])
    return g
end

"""
    [f g ...]  (hcat)

Port of @trigtech/horzcat.m: concatenate the columns of TRIGTECH objects
(empty arguments are ignored).
"""
function Base.hcat(f::TrigTech, args::Union{TrigTech,AbstractArray}...)
    vs = Any[f, args...]
    empties = [_tt_isemptyarg(v) for v in vs]
    all(empties) && return vs[1]
    vs = vs[.!empties]
    if !all(v -> v isa TrigTech, vs)
        cheb_error("CHEBFUN:TRIGTECH:horzcat:typeMismatch",
                   "Incompatible operation between objects. Make sure functions are of the same type.")
    end
    n = maximum(length, vs)
    F = [prolong(v, n) for v in vs]
    out = copy(vs[1])
    out.coeffs = reduce(hcat, [v.coeffs for v in F])
    out.values = reduce(hcat, [v.values for v in F])
    out.isReal = reduce(vcat, [v.isReal for v in F])
    return out
end

"""Port of @trigtech/fliplr.m (flip the columns; isReal is unchanged)."""
function fliplr(f::TrigTech)
    f = copy(f)
    f.values = reverse(f.values; dims = 2)
    f.coeffs = reverse(f.coeffs; dims = 2)
    return f
end

"""Port of @trigtech/flipud.m: x -> f(-x)."""
function flipud(f::TrigTech)
    f = copy(f)
    V = f.values
    f.values = [V[1:1, :]; V[end:-1:2, :]]
    C = f.coeffs
    if isodd(size(C, 1))
        f.coeffs = C[end:-1:1, :]
    else
        C = copy(C)
        T = eltype(C)
        C[1] = conj(C[1])
        C[2:end, :] = C[end:-1:2, :]
        f.coeffs = C
    end
    return f
end

"""
    domainCheck(f, g)

Port of @trigtech/domainCheck.m.  A TRIGTECH lives on [-1, 1].
"""
domainCheck(f::TrigTech, g::TrigTech) = _tt_domainCheck(f, g)
domainCheck(f::TrigTech, g::AbstractVector) = _tt_domainCheck(f, g)
domainCheck(f::AbstractVector, g::TrigTech) = _tt_domainCheck(f, g)
function _tt_domainCheck(f, g)
    fIsEmpty = isempty(f)
    gIsEmpty = isempty(g)
    if fIsEmpty && gIsEmpty
        return true
    elseif xor(fIsEmpty, gIsEmpty)
        return false
    end
    fd = f isa TrigTech ? [-1.0, 1.0] : Float64[f[1], f[end]]
    gd = g isa TrigTech ? [-1.0, 1.0] : Float64[g[1], g[end]]
    return norm(fd - gd, Inf) < 1e-15
end

"""Port of @trigtech/normest.m is in feval.jl; conv is not supported."""
conv(f::TrigTech, args...) = _tt_conv_error()
conv(f::Union{Number,AbstractArray}, g::TrigTech, args...) = _tt_conv_error()
_tt_conv_error() = cheb_error("CHEBFUN:TRIGTECH:conv:NotSupported",
                              "CONV is not supported for trigtech objects. Use the function CIRCCONV.")

"""Port of @trigtech/fracInt.m (not supported)."""
fracInt(f::TrigTech, args...) =
    cheb_error("CHEBFUN:TRIGTECH:fracInt:noSupport",
               "Fractional integrals of TRIGTECH objects are not yet supported.")

"""Port of @trigtech/transpose.m (not possible)."""
Base.transpose(f::TrigTech) =
    cheb_error("CHEBFUN:TRIGTECH:transpose:notpossible", "TRIGTECH objects are not transposable.")
"""Port of @trigtech/ctranspose.m (not possible)."""
Base.adjoint(f::TrigTech) =
    cheb_error("CHEBFUN:TRIGTECH:ctranspose:notpossible", "TRIGTECH objects are not transposable.")

# -------------------------------------------------------------- plotting -----

"""Port of @trigtech/dispData.m."""
dispData(f::TrigTech) = [MStruct(name = "trig", data = Float64[])]

"""
    plotData(f::TrigTech, g=nothing, h=nothing)

Port of @trigtech/plotData.m: the data used to plot f (or f against g, and
h).  Returns an MStruct with fields xLine, yLine, xPoints, yPoints, yLim,
defaultXLim, defaultYLim (and xLim, fGrid, gGrid, zLine, ... for curves).
"""
function plotData(f::TrigTech, g = nothing, h = nothing)
    len = maximum([length(f), g isa TrigTech ? length(g) : 0, h isa TrigTech ? length(h) : 0])
    npts = min(max(501, Int(mround(4 * pi * len))), techPref(TrigTech).maxLength)
    data = MStruct(xLine = Float64[], yLine = Float64[], xPoints = Float64[], yPoints = Float64[],
                   yLim = Float64[], defaultXLim = 1, defaultYLim = 1)
    if g === nothing || (g isa AbstractArray && isempty(g))
        data.xLine = trigpts(npts)
        tmp = prolong(f, npts)
        data.yLine = tmp.values
        data.xPoints = points(f)
        data.yPoints = f.values
        if isreal(f)
            data.yLine = real.(data.yLine)
            data.yPoints = real.(data.yPoints)
        end
        data.yLim = [mminimum(vec(data.yLine)), mmaximum(vec(data.yLine))]
    elseif g isa TrigTech
        data.fGrid = MStruct(xLine = trigpts(TrigTech, size(f.values, 1)), xPoints = trigpts(TrigTech, len))
        data.gGrid = MStruct(xLine = trigpts(npts), xPoints = trigpts(len))
        data.xLine = get(prolong(f, npts), :values)
        data.yLine = get(prolong(g, npts), :values)
        data.xPoints = get(prolong(f, len), :values)
        data.yPoints = get(prolong(g, len), :values)
        if isreal(f)
            data.xLine = real.(data.xLine)
            data.xPoints = real.(data.xPoints)
        end
        if isreal(g)
            data.yLine = real.(data.yLine)
            data.yPoints = real.(data.yPoints)
        end
        xdata = [rowmat(get(f, :lval)); data.xLine; rowmat(get(f, :rval))]
        data.xLim = [mminimum(vec(xdata)), mmaximum(vec(xdata))]
        ydata = [rowmat(get(g, :lval)); data.yLine; rowmat(get(g, :rval))]
        data.yLim = [mminimum(vec(ydata)), mmaximum(vec(ydata))]
        data.xLine = xdata
        data.yLine = ydata
        if h isa TrigTech
            data.hGrid = MStruct(xLine = trigpts(npts), xPoints = trigpts(len))
            data.zLine = get(prolong(h, npts), :values)
            data.zPoints = get(prolong(h, len), :values)
            if isreal(h)
                data.zLine = real.(data.zLine)
                data.zPoints = real.(data.zPoints)
            end
        end
    else
        cheb_error("CHEBFUN:TRIGTECH:plotData:DataType", "Invalid data types.")
    end
    return data
end

"""
    plotregionData(u::TrigTech, userEps=eps)

Port of @trigtech/plotregionData.m: the strip of analyticity implied by the
length of u (boundary, xlim, ylim, auxiliary).
"""
function plotregionData(u::TrigTech, userEps = eps(), ignored = nothing)
    u = simplify(u)
    M = length(u)
    N = isodd(M) ? (M - 1) ÷ 2 : M ÷ 2 - 1
    a = im * mlog(1 / userEps) / (pi * N)
    return MStruct(boundary = [-1 + a; 1 + a; NaN; -1 - a; 1 - a],
                   xlim = [-1.1, 1.1],
                   ylim = [-1.1 * imag(a), 1.1 * imag(a)],
                   auxiliary = [-1 + a; -1 - a; NaN; 1 + a; 1 - a])
end

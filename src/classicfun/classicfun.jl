# Port of the abstract class @classicfun (constructor and all methods).
#
# A CLASSICFUN (BndFun or UnbndFun) has fields `domain` (two endpoints),
# `mapping` (a Mapping from [-1,1] to the domain) and `onefun` (a ONEFUN on
# [-1,1]).  Almost all methods delegate to the ONEFUN.  As MATLAB objects have
# value semantics, every method that modifies a field first copies `f`.

const _CFNum = Union{Number,AbstractArray{<:Number}}

# Empty CLASSICFUN of the same class as f (MATLAB methods return [] here; an
# empty object of the class is the Julia equivalent).
_cf_emptyfun(::Type{T}) where {T<:ClassicFun} = T(Float64[], nothing, nothing)
_cf_emptyfun(f::ClassicFun) = _cf_emptyfun(typeof(f))

# Apply a unary ONEFUN method (an empty FUN, whose ONEFUN is MATLAB [], is
# returned unchanged, as MATLAB's op([]) = []).
_cf_unary(f::ClassicFun, fn) = f.onefun === nothing ? f : _cf_setonefun(f, fn(f.onefun))

# Return a copy of f with the onefun replaced.
function _cf_setonefun(f::ClassicFun, onefun)
    f = copy(f)
    f.onefun = onefun
    return f
end

# ---------------------------------------------------------- constructor -----
"""
    classicfun_constructor(op, data=MStruct(), pref=chebfunpref())

Port of `classicfun.constructor`: constructs a BndFun or an UnbndFun,
depending on whether `data.domain` (default `pref.domain`) is bounded.
"""
function classicfun_constructor(op = nothing, data = nothing, pref = nothing)
    data = _cf_isemptydata(data) ? MStruct() : copy(data)
    pref = pref === nothing ? chebfunpref() : chebfunpref(pref)

    # Parse the inputs:
    if !isfield(data, :domain) || _isemptyval(data.domain)
        data.domain = pref.domain
    end

    if !any(isinf, data.domain)
        # Construct a BNDFUN object:
        return bndfun(op, data, pref)
    else
        # Construct an UNBNDFUN object:
        return unbndfun(op, data, pref)
    end
end

"""Port of classicfun/isPeriodicTech: test if the ONEFUN is periodic."""
isPeriodicTech(f::ClassicFun) = isPeriodicTech(f.onefun)

# Call syntax f(x) = feval(f, x) for all FUN objects.
(f::Fun)(x) = feval(f, x)

"""`make(f, args...)` for an instance (MATLAB `f.make(...)`)."""
make(f::ClassicFun, args...) = make(typeof(f), args...)

# --------------------------------------------------------- simple methods ---
"""Port of @classicfun/abs.m."""
Base.abs(f::ClassicFun, args...) = _cf_unary(f, o -> abs(o, args...))

"""Port of @classicfun/and.m."""
and(f::ClassicFun, g::ClassicFun) = _cf_unary(f, o -> and(o, g.onefun))
Base.:&(f::ClassicFun, g::ClassicFun) = and(f, g)

"""Port of @classicfun/or.m."""
or(f::ClassicFun, g::ClassicFun) = _cf_unary(f, o -> or(o, g.onefun))
Base.:|(f::ClassicFun, g::ClassicFun) = or(f, g)

"""Port of @classicfun/not.m."""
not(f::ClassicFun) = _cf_unary(f, o -> not(o))
Base.:!(f::ClassicFun) = not(f)

"""
    any(f::ClassicFun, dim=1)

Port of @classicfun/any.m: `dim = 1` tests whether any value of each column
is nonzero (returns the ONEFUN result); `dim = 2` returns a CLASSICFUN which
is nonzero where any of the columns is nonzero.
"""
function Base.any(f::ClassicFun, dim::Integer = 1)
    if dim == 1
        return any(f.onefun, 1)
    elseif dim == 2
        return _cf_unary(f, o -> any(o, 2))
    end
    cheb_error("CHEBFUN:CLASSICFUN:any:dim", "DIM input must be 1 or 2.")
end

"""Port of @classicfun/assignColumns.m."""
assignColumns(f::ClassicFun, colIdx, g::ClassicFun) =
    _cf_unary(f, o -> assignColumns(o, colIdx, g.onefun))
assignColumns(f::ClassicFun, colIdx, g) = _cf_unary(f, o -> assignColumns(o, colIdx, g))

"""Port of @classicfun/chebcoeffs.m."""
chebcoeffs(f::ClassicFun, args...) = chebcoeffs(f.onefun, args...)

"""Port of @classicfun/conj.m."""
Base.conj(f::ClassicFun) = _cf_unary(f, o -> conj(o))

"""Port of @classicfun/ctranspose.m: CLASSICFUN objects are not transposable."""
Base.adjoint(f::ClassicFun) =
    cheb_error("CHEBFUN:CLASSICFUN:ctranspose:notPossible",
               "CLASSICFUN objects are not transposable.")
ctranspose(f::ClassicFun) = adjoint(f)

"""Port of @classicfun/transpose.m: CLASSICFUN objects are not transposable."""
Base.transpose(f::ClassicFun) =
    cheb_error("CHEBFUN:CLASSICFUN:transpose:notpossible",
               "CLASSICFUN objects are not transposable.")

"""Port of @classicfun/dispData.m."""
dispData(f::ClassicFun) = dispData(f.onefun)

"""Port of @classicfun/extractColumns.m."""
extractColumns(f::ClassicFun, colIdx) = _cf_unary(f, o -> extractColumns(o, colIdx))

"""Port of @classicfun/fix.m."""
fix(f::ClassicFun) = _cf_unary(f, o -> fix(o))

"""Port of @classicfun/floor.m."""
Base.floor(f::ClassicFun) = _cf_unary(f, o -> floor(o))

"""Port of @classicfun/round.m."""
Base.round(f::ClassicFun) = _cf_unary(f, o -> round(o))

"""Port of @classicfun/fliplr.m (flip the columns of an array-valued FUN)."""
fliplr(f::ClassicFun) = _cf_unary(f, o -> fliplr(o))

"""Port of @classicfun/imag.m."""
Base.imag(f::ClassicFun) = _cf_unary(f, o -> imag(o))

"""Port of @classicfun/real.m."""
Base.real(f::ClassicFun) = _cf_unary(f, o -> real(o))

"""Port of @classicfun/sign.m."""
Base.sign(f::ClassicFun, args...) = _cf_unary(f, o -> sign(o, args...))

"""Port of @classicfun/logical.m."""
logical(f::ClassicFun) = _cf_unary(f, o -> logical(o))

"""Port of @classicfun/polyfit.m."""
polyfit(y::ClassicFun, n::Integer) = _cf_setonefun(y, polyfit(y.onefun, n))

"""Port of @classicfun/simplify.m."""
function simplify(f::ClassicFun, args...)
    isempty(f) && return f
    return _cf_unary(f, o -> simplify(o, args...))
end

"""Port of @classicfun/get.m."""
function get(f::ClassicFun, prop::Union{Symbol,AbstractString})
    p = Symbol(prop)
    if p === :domain
        return f.domain
    elseif p === :onefun
        return f.onefun
    elseif p === :mapping
        return f.mapping
    elseif p === :exponents
        if issing(f)
            return get(f.onefun, p)
        else
            return [0.0, 0.0]
        end
    elseif p === :deltas
        return zeros(0, 0)
    elseif p === :points
        out = get(f.onefun, p)
        return f.mapping.For(out)
    end
    return get(f.onefun, p)
end

"""Port of @classicfun/horzcat.m: concatenate the columns of CLASSICFUNs."""
function Base.hcat(f::ClassicFun, gs::ClassicFun...)
    args = ClassicFun[f, gs...]
    empties = isempty.(args)
    if all(empties)
        return args[1]
    end
    args = args[.!empties]
    out = copy(args[1])
    onefuns = [g.onefun for g in args]
    out.onefun = hcat(onefuns...)
    return out
end
horzcat(f::ClassicFun, gs::ClassicFun...) = hcat(f, gs...)

"""Port of @classicfun/isdelta.m (always false)."""
isdelta(f::ClassicFun) = false

"""Port of @classicfun/isempty.m."""
Base.isempty(f::ClassicFun) = f.onefun === nothing || isempty(f.onefun)

"""Port of @classicfun/isequal.m."""
Base.isequal(f::ClassicFun, g::ClassicFun) =
    length(f.domain) == length(g.domain) && all(f.domain .== g.domain) &&
    isequal(f.onefun, g.onefun)

"""Port of @classicfun/isfinite.m."""
Base.isfinite(f::ClassicFun) = isfinite(f.onefun)

"""Port of @classicfun/isinf.m."""
Base.isinf(f::ClassicFun) = isinf(f.onefun)

"""Port of @classicfun/isnan.m."""
Base.isnan(f::ClassicFun) = isnan(f.onefun)

"""Port of @classicfun/isreal.m."""
Base.isreal(f::ClassicFun) = isreal(f.onefun)

"""Port of @classicfun/issing.m: true if the ONEFUN is a SINGFUN."""
issing(f::ClassicFun) = f.onefun isa SingFun

"""Port of @classicfun/iszero.m."""
Base.iszero(f::ClassicFun) = isempty(f) ? true : iszero(f.onefun)

"""Port of @classicfun/length.m."""
Base.length(f::ClassicFun) = f.onefun === nothing ? 0 : length(f.onefun)

"""Port of @classicfun/size.m."""
Base.size(f::ClassicFun) = f.onefun === nothing ? (0, 0) : size(f.onefun)
Base.size(f::ClassicFun, d::Integer) = f.onefun === nothing ? 0 : size(f.onefun, d)

"""Port of @classicfun/lval.m: value(s) at the left endpoint of the domain."""
lval(f::ClassicFun) = lval(f.onefun)

"""Port of @classicfun/rval.m: value(s) at the right endpoint of the domain."""
rval(f::ClassicFun) = rval(f.onefun)

"""Vertical scale of the ONEFUN (MATLAB `get(f, 'vscale')`)."""
vscale(f::ClassicFun) = vscale(f.onefun)

"""Happiness of the ONEFUN (MATLAB `get(f, 'ishappy')`)."""
ishappy(f::ClassicFun) = ishappy(f.onefun)

"""
    g = mat2cell(f, M, N)

Port of @classicfun/mat2cell.m: break an array-valued CLASSICFUN into a
vector of CLASSICFUNs (MATLAB cell array).  `M` must be 1; `mat2cell(f, N)`
and `mat2cell(f)` are also accepted.
"""
function mat2cell(f::ClassicFun, M = nothing, N = nothing)
    if isempty(f)
        return f
    end
    m = size(f.onefun, 2)
    if M === nothing && N === nothing
        M = 1
        N = ones(Int, m)
    elseif N === nothing
        N = M
        M = 1
    end
    if !(M isa Number) || M != 1
        cheb_error("CHEBFUN:CLASSICFUN:mat2cell:size",
                   "Input arguments, M and N, must sum to each dimension of the input size, [1,$(size(f.onefun, 2))].")
    end
    oneFuns = mat2cell(f.onefun, M, N)
    g = Vector{Any}(undef, length(N))
    for k in 1:length(N)
        data = MStruct(domain = f.domain)
        g[k] = make(typeof(f), oneFuns[k], data)
    end
    return [x for x in g]
end

"""
    vals, pos = minandmax(f::ClassicFun)

Port of @classicfun/minandmax.m: global minimum (first row) and maximum
(second row) of each column of `f` and their locations.
"""
function minandmax(f::ClassicFun)
    vals, onefunPos = minandmax(f.onefun)
    pos = f.mapping.For(onefunPos)
    return vals, pos
end

"""
    maximum(f::ClassicFun)        # MATLAB maxVal = max(f)
    findmax(f::ClassicFun)        # MATLAB [maxVal, maxPos] = max(f)

Port of @classicfun/max.m (1 x m rows).
"""
function Base.findmax(f::ClassicFun)
    vals, pos = minandmax(f)
    return vals[2:2, :], pos[2:2, :]
end
Base.maximum(f::ClassicFun) = findmax(f)[1]

"""
    minimum(f::ClassicFun)        # MATLAB minVal = min(f)
    findmin(f::ClassicFun)        # MATLAB [minVal, minPos] = min(f)

Port of @classicfun/min.m (1 x m rows).
"""
function Base.findmin(f::ClassicFun)
    vals, pos = minandmax(f)
    return vals[1:1, :], pos[1:1, :]
end
Base.minimum(f::ClassicFun) = findmin(f)[1]

# ------------------------------------------------------------ arithmetic ----
"""
    plus(f, g)

Port of @classicfun/plus.m: CLASSICFUN + CLASSICFUN, CLASSICFUN + double,
double + CLASSICFUN.
"""
function plus(f::ClassicFun, g::ClassicFun)
    if isempty(f) || isempty(g)       # CLASSICFUN + [] = []
        return _cf_emptyfun(f)
    end
    return _cf_setonefun(f, plus(f.onefun, g.onefun))    # CLASSICFUN + CLASSICFUN
end
function plus(f::ClassicFun, g::_CFNum)
    if isempty(f) || isempty(g)
        return _cf_emptyfun(f)
    end
    return _cf_setonefun(f, plus(f.onefun, _cf_float(g)))           # CLASSICFUN + double
end
function plus(f::_CFNum, g::ClassicFun)
    if isempty(f) || isempty(g)
        return _cf_emptyfun(g)
    end
    return _cf_setonefun(g, plus(g.onefun, _cf_float(f)))           # double + CLASSICFUN
end

"""Port of @classicfun/uminus.m."""
uminus(f::ClassicFun) = _cf_unary(f, o -> uminus(o))

"""Port of @classicfun/uplus.m."""
uplus(f::ClassicFun) = f

"""Port of @classicfun/minus.m: `plus(f, uminus(g))`."""
minus(f::ClassicFun, g::ClassicFun) = plus(f, uminus(g))
minus(f::ClassicFun, g::_CFNum) = plus(f, -g)
minus(f::_CFNum, g::ClassicFun) = plus(f, uminus(g))

"""
    times(f, g, args...)

Port of @classicfun/times.m (pointwise multiplication, MATLAB `.*`).
"""
function times(f::ClassicFun, g::ClassicFun, args...)
    if isempty(f) || isempty(g)       # CLASSICFUN .* [] = []
        return _cf_emptyfun(f)
    end
    return _cf_unary(f, o -> times(o, g.onefun, args...))
end
function times(f::ClassicFun, g::_CFNum, args...)
    if isempty(f) || isempty(g)
        return _cf_emptyfun(f)
    end
    return _cf_setonefun(f, times(f.onefun, _cf_float(g), args...))
end
function times(f::_CFNum, g::ClassicFun, args...)
    if isempty(f) || isempty(g)
        return _cf_emptyfun(g)
    end
    return _cf_setonefun(g, times(_cf_float(f), g.onefun, args...))
end

"""
    mtimes(f, c)

Port of @classicfun/mtimes.m: CLASSICFUN * double and double * CLASSICFUN
(MATLAB `*`).  Use `times` (`.*`) to multiply two CLASSICFUNs.
"""
function mtimes(f::ClassicFun, c::_CFNum)
    if isempty(f) || isempty(c)       # CLASSICFUN * [] = []
        return _cf_emptyfun(f)
    elseif _cf_isdouble(c)               # CLASSICFUN * double
        return _cf_setonefun(f, f.onefun * _cf_float(c))
    end
    cheb_error("CHEBFUN:CLASSICFUN:mtimes:classicfunMtimesUnknown",
               "mtimes does not know how to multiply a CLASSICFUN and a $(_cf_mclass(c)).")
end
function mtimes(f::_CFNum, c::ClassicFun)
    if isempty(f) || isempty(c)
        return _cf_emptyfun(c)
    end
    # CLASSICFUN is not the first input
    if length(f) > 1
        cheb_error("CHEBFUN:CLASSICFUN:mtimes:size", "Inner matrix dimensions must agree.")
    end
    return _cf_setonefun(c, c.onefun * _cf_float(f))
end
function mtimes(f::ClassicFun, c::ClassicFun)
    if isempty(f) || isempty(c)
        return _cf_emptyfun(f)
    end
    cheb_error("CHEBFUN:CLASSICFUN:mtimes:classicfunMtimesClassicfun",
               "Use .* to multiply CLASSICFUN objects.")
end

"""
    power(f, b)

Port of @classicfun/power.m (MATLAB `f.^b`): if `f` has a root at an
endpoint its ONEFUN is first cast to a SINGFUN.
"""
function power(f::ClassicFun, b::_CFNum)
    lv = get(f, :lval)          # Value at left of domain.
    rv = get(f, :rval)          # Value at right of domain.
    tol = 1e3 * eps() .* get(f, :vscale)  # Tolerance for a root.
    f = copy(f)
    if (any(abs.(lv) .< tol) || any(abs.(rv) .< tol)) && !(f.onefun isa SingFun)
        f.onefun = singfun(f.onefun)      # Cast f.onefun to a SINGFUN.
    end
    f.onefun = power(f.onefun, _cf_float(b))
    return f
end

"""
    rdivide(f, g, args...)

Port of @classicfun/rdivide.m (MATLAB `f./g`).  Boundary roots of a
CLASSICFUN denominator are extracted first (see `extractBoundaryRoots`).
"""
function rdivide(f::ClassicFun, g::ClassicFun, args...)
    if isempty(f) || isempty(g)
        return _cf_emptyfun(f)
    end
    g = extractBoundaryRoots(g)
    return _cf_setonefun(f, rdivide(f.onefun, g.onefun, args...))   # CLASSICFUN ./ CLASSICFUN
end
function rdivide(f::ClassicFun, g::_CFNum, args...)
    if isempty(f) || isempty(g)
        return _cf_emptyfun(f)
    end
    return _cf_setonefun(f, rdivide(f.onefun, _cf_float(g), args...))          # CLASSICFUN ./ DOUBLE
end
function rdivide(f::_CFNum, g::ClassicFun, args...)
    if isempty(f) || isempty(g)
        return _cf_emptyfun(g)
    end
    g = extractBoundaryRoots(g)
    return _cf_setonefun(g, rdivide(_cf_float(f), g.onefun, args...))          # DOUBLE ./ CLASSICFUN
end

# Julia operators with MATLAB meaning.
Base.:+(f::ClassicFun, g::ClassicFun) = plus(f, g)
Base.:+(f::ClassicFun, g::_CFNum) = plus(f, g)
Base.:+(f::_CFNum, g::ClassicFun) = plus(f, g)
Base.:+(f::ClassicFun) = uplus(f)
Base.:-(f::ClassicFun, g::ClassicFun) = minus(f, g)
Base.:-(f::ClassicFun, g::_CFNum) = minus(f, g)
Base.:-(f::_CFNum, g::ClassicFun) = minus(f, g)
Base.:-(f::ClassicFun) = uminus(f)
Base.:*(f::ClassicFun, c::_CFNum) = mtimes(f, c)
Base.:*(c::_CFNum, f::ClassicFun) = mtimes(c, f)
Base.:*(f::ClassicFun, g::ClassicFun) = mtimes(f, g)

# ------------------------------------------------------------- roots etc. ---
"""
    roots(f::ClassicFun, args...)

Port of @classicfun/roots.m: roots of the ONEFUN mapped to the domain of `f`.
Options are passed on to the ONEFUN `roots` (e.g. `roots(f, "complex", 1)`).
"""
roots(f::ClassicFun, args...) = _classicfun_roots(f, args...)
function _classicfun_roots(f::ClassicFun, args...)
    if isempty(f)
        return Float64[]
    end
    onefunRoots = roots(f.onefun, args...)
    return f.mapping.For(onefunRoots)
end

"""
    sample(f::ClassicFun, args...; nargout=1)

Port of @classicfun/sample.m: values (and, with `nargout = 2`, the points
mapped to the domain of `f`) of the ONEFUN at its sample points.
"""
function sample(f::ClassicFun, args...; nargout::Int = 1)
    if nargout > 1
        out = sample(f.onefun, args...; nargout = nargout)
        return (out[1], f.mapping.For(out[2]), out[3:end]...)
    end
    return sample(f.onefun, args...; nargout = nargout)
end

"""Port of @classicfun/trigcoeffs.m."""
trigcoeffs(f::ClassicFun, N = length(f)) = trigcoeffs(f.onefun, N)

"""Port of @classicfun/truncCoeffs.m."""
truncCoeffs(f::ClassicFun, N) = truncCoeffs(f.onefun, N)

"""Port of @classicfun/plotregionData.m (data only)."""
plotregionData(u::ClassicFun, userEps = eps(), numpts = 500) =
    plotregionData(u.onefun, userEps, numpts)

"""Port of @classicfun/removeDeltas.m (a CLASSICFUN has no deltas)."""
removeDeltas(F::ClassicFun) = F

# Not ported (purely graphical): @classicfun/plot.m, plot3.m, plotcoeffs.m.

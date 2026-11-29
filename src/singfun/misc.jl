# Queries, elementary operations and other small methods of SINGFUN.  Ports
# of @singfun/abs.m, and.m, any.m, cell2mat.m, conj.m, ctranspose.m,
# dispData.m, extractColumns.m, fix.m, fliplr.m, flipud.m, floor.m, get.m,
# imag.m, isdecay.m, isempty.m, isequal.m, isfinite.m, isinf.m, isnan.m,
# isreal.m, iszero.m, length.m, logical.m, mat2cell.m, normest.m, not.m,
# or.m, poly.m, real.m, sample.m, sign.m, size.m, transpose.m.

"""Port of @singfun/isempty.m."""
Base.isempty(f::SingFun) = f.smoothPart === nothing || isempty(f.smoothPart)

"""Port of @singfun/length.m: length of the smooth part."""
Base.length(f::SingFun) = f.smoothPart === nothing ? 0 : length(f.smoothPart)

"""Port of @singfun/size.m: size of the smooth part."""
Base.size(f::SingFun) = f.smoothPart === nothing ? (0, 0) : size(f.smoothPart)
Base.size(f::SingFun, d::Integer) = f.smoothPart === nothing ? 0 : size(f.smoothPart, d)

"""
    get(f::SingFun, prop)

Port of @singfun/get.m: "values", "lval", "rval", "smoothPart",
"exponents"; other properties are those of the smooth part.
"""
function get(f::SingFun, prop::Union{Symbol,AbstractString})
    p = Symbol(prop)
    if p === :values
        pts = get(f.smoothPart, :points)
        return feval(f, pts)
    elseif p === :lval
        return feval(f, -1.0)
    elseif p === :rval
        return feval(f, 1.0)
    elseif p === :smoothPart
        return f.smoothPart
    elseif p === :exponents
        return f.exponents
    end
    return get(f.smoothPart, p)
end

# Julia conveniences mirroring get(f, 'vscale') / get(f, 'ishappy').
vscale(f::SingFun) = vscale(f.smoothPart)
ishappy(f::SingFun) = ishappy(f.smoothPart)

"""Port of @singfun/abs.m (extra arguments are ignored, as in MATLAB)."""
function Base.abs(f::SingFun, varargin...)
    f = copy(f)
    f.smoothPart = abs(f.smoothPart)
    return f
end

"""Port of @singfun/real.m: returns a SMOOTHFUN if the result is smooth."""
function Base.real(f::SingFun)
    isempty(f) && return f
    f = copy(f)
    f.smoothPart = real(f.smoothPart)
    return issmooth(f) ? f.smoothPart : f
end

"""Port of @singfun/imag.m: returns a SMOOTHFUN if the result is smooth."""
function Base.imag(f::SingFun)
    isempty(f) && return f
    f = copy(f)
    f.smoothPart = imag(f.smoothPart)
    return issmooth(f) ? f.smoothPart : f
end

"""Port of @singfun/conj.m: returns a SMOOTHFUN if the result is smooth."""
function Base.conj(f::SingFun)
    isempty(f) && return f
    f = copy(f)
    f.smoothPart = conj(f.smoothPart)
    return issmooth(f) ? f.smoothPart : f
end

"""Port of @singfun/ctranspose.m (not possible)."""
Base.adjoint(f::SingFun) =
    cheb_error("CHEBFUN:SINGFUN:ctranspose:notPossible", "SINGFUN objects are not transposable.")

"""Port of @singfun/transpose.m (not possible)."""
Base.transpose(f::SingFun) =
    cheb_error("CHEBFUN:SINGFUN:transpose:notPossible", "SINGFUN objects are not transposable.")

"""Port of @singfun/dispData.m: data displayed by DISPLAY."""
dispData(f::SingFun) = [MStruct(name = "exponents", data = f.exponents)]

"""Port of @singfun/extractColumns.m (SINGFUNs have one column)."""
function extractColumns(f::SingFun, colIdx)
    if numel(colIdx) != 1 || colIdx[1] != 1
        cheb_error("CHEBFUN:SINGFUN:extractColumns:dim", "Index exceeds matrix dimensions.")
    end
    return f
end

"""Port of @singfun/cell2mat.m (not possible)."""
cell2mat(f::SingFun) =
    cheb_error("CHEBFUN:SINGFUN:cell2mat:notPossible", "SINGFUN does not support array-valued objects")

"""Port of @singfun/mat2cell.m: `{f}`."""
mat2cell(f::SingFun, M = nothing, N = nothing) = OneFun[f]

"""Port of @singfun/fix.m (not supported)."""
fix(f::SingFun) = cheb_error("CHEBFUN:SINGFUN:fix:notSupported", "SINGFUN does not support FIX.")

"""Port of @singfun/floor.m (not supported)."""
Base.floor(f::SingFun) = cheb_error("CHEBFUN:SINGFUN:floor:notSupported", "SINGFUN does not support FLOOR.")

"""Port of @singfun/fliplr.m: a SINGFUN is a column; nothing to do."""
fliplr(f::SingFun) = f

"""Port of @singfun/flipud.m: `f(-x)`."""
function flipud(f::SingFun)
    f = copy(f)
    f.smoothPart = flipud(f.smoothPart)
    f.exponents = reverse(f.exponents)
    return f
end

"""
    isdecay(f::SingFun)

Port of @singfun/isdecay.m: whether `f` decays at the left/right endpoint
(a 2 x 1 Bool matrix, as the SMOOTHFUN method).
"""
function isdecay(f::SingFun)
    out = Bool[v != 0 for v in isdecay(f.smoothPart)]
    if !out[1] && f.exponents[1] > 1
        out[1] = true
    end
    if !out[2] && f.exponents[2] > 1
        out[2] = true
    end
    return out
end

# isequal: SMOOTHFUN arguments are converted to SINGFUNs.
function _singfun_isequal(f, g)
    tol = chebfunpref().blowupPrefs.exponentTol
    if f isa SmoothFun
        f = singfun_smoothFun2SingFun(f)
    end
    if g isa SmoothFun
        g = singfun_smoothFun2SingFun(g)
    end
    return all(abs.(f.exponents .- g.exponents) .< tol) &&
           mtrue(isequal(f.smoothPart, g.smoothPart))
end
"""Port of @singfun/isequal.m."""
Base.isequal(f::SingFun, g::SingFun) = _singfun_isequal(f, g)
Base.isequal(f::SingFun, g::SmoothFun) = _singfun_isequal(f, g)
Base.isequal(f::SmoothFun, g::SingFun) = _singfun_isequal(f, g)

"""Port of @singfun/isfinite.m."""
function Base.isfinite(f::SingFun)
    tol = chebfunpref().blowupPrefs.exponentTol
    return all(f.exponents .> -tol) && mtrue(isfinite(f.smoothPart))
end

"""Port of @singfun/isinf.m."""
Base.isinf(f::SingFun) = !isfinite(f)

"""Port of @singfun/isnan.m."""
Base.isnan(f::SingFun) = mtrue(isnan(f.smoothPart)) || any(isnan, feval(f, [-1.0, 1.0]))

"""Port of @singfun/isreal.m."""
Base.isreal(f::SingFun) = isreal(f.smoothPart)

"""Port of @singfun/iszero.m."""
Base.iszero(f::SingFun) = f.smoothPart === nothing ? true : iszero(f.smoothPart)

"""Port of @singfun/normest.m: estimate of the norm of the smooth part."""
normest(f::SingFun) = normest(f.smoothPart)

"""Port of @singfun/logical.m."""
logical(f::SingFun) = logical(f.smoothPart)

"""Port of @singfun/not.m."""
not(f::SingFun) = not(f.smoothPart)
Base.:!(f::SingFun) = not(f)

"""Port of @singfun/and.m (`f & g` of the smooth parts)."""
and(f::SingFun, g::SingFun) = and(f.smoothPart, g.smoothPart)
"""Port of @singfun/or.m (`f | g` of the smooth parts)."""
or(f::SingFun, g::SingFun) = or(f.smoothPart, g.smoothPart)
Base.:&(f::SingFun, g::SingFun) = and(f, g)
Base.:|(f::SingFun, g::SingFun) = or(f, g)
for T in _SF_OTHERS
    @eval and(f::SingFun, g::$T) = and(f.smoothPart, g)
    @eval and(f::$T, g::SingFun) = and(f, g.smoothPart)
    @eval or(f::SingFun, g::$T) = or(f.smoothPart, g)
    @eval or(f::$T, g::SingFun) = or(f, g.smoothPart)
    @eval Base.:&(f::SingFun, g::$T) = and(f, g)
    @eval Base.:&(f::$T, g::SingFun) = and(f, g)
    @eval Base.:|(f::SingFun, g::$T) = or(f, g)
    @eval Base.:|(f::$T, g::SingFun) = or(f, g)
end

"""Port of @singfun/any.m: `any` of the smooth part along `dim`."""
Base.any(f::SingFun, dim::Integer = 1) = any(f.smoothPart, dim)

"""Port of @singfun/poly.m (not supported)."""
poly(f::SingFun, varargin...) =
    cheb_error("CHEBFUN:SINGFUN:poly:noSupport", "POLY does not support SINGFUN objects.")

"""
    sign(f::SingFun, pref=nothing)

Port of @singfun/sign.m: the sign of the smooth part.
"""
function Base.sign(f::SingFun, pref = nothing)
    g = f.smoothPart
    if isreal(f)
        return sign(g)
    end
    if pref === nothing
        pref = techPref(ChebTech)
    end
    return sign(g, pref)
end

"""
    sample(f::SingFun, n=length(f); nargout=1)

Port of @singfun/sample.m: values of `f` at the `n` points of the smooth
part's grid (`nargout=2` also returns the points).  (MATLAB's sample.m uses
an undefined variable `x` for the points; here the grid of the smooth part
is used, which is what the code intends.)
"""
function sample(f::SingFun, n = nothing; nargout::Int = 1)
    if n === nothing
        n = length(f)
    end
    out = sample(f.smoothPart, n)
    values = out isa Tuple ? out[1] : out
    x = chebpts(typeof(f.smoothPart), n)
    if f.exponents[1] != 0
        values = values .* fdpow(1 .+ x, f.exponents[1])
    end
    if f.exponents[2] != 0
        values = values .* fdpow(1 .- x, f.exponents[2])
    end
    return nargout > 1 ? (values, x) : values
end

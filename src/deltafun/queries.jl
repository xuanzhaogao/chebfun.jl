# Port of @deltafun queries and simple wrappers:
#   isempty.m, isequal.m, isfinite.m, isinf.m, isnan.m, isreal.m, issing.m,
#   iszero.m, length.m, size.m, domain.m, get.m, subsref.m ('.' and '()'),
#   lval.m, rval.m, chebcoeffs.m, normest.m, sample.m, mat2cell.m,
#   dispData.m, fliplr.m, transpose.m, ctranspose.m, compose.m

"""Port of @deltafun/isempty.m."""
Base.isempty(f::DeltaFun) = isempty(f.deltaLoc) && (f.funPart === nothing || isempty(f.funPart))

"""
    isequal(f::DeltaFun, g::DeltaFun)

Port of @deltafun/isequal.m: same funPart and the same delta functions (up to
`proximityTol` in the locations and `deltaTol` in the magnitudes).
"""
function Base.isequal(f::DeltaFun, g::DeltaFun)
    # Get the tolerances:
    pref = chebfunpref()
    proximityTol = pref.deltaPrefs.proximityTol
    deltaTol = pref.deltaPrefs.deltaTol

    # Trivial cases:
    if isempty(f) && isempty(g)
        return true
    elseif xor(isempty(f), isempty(g))
        return false
    end

    # Non-trivial cases
    if !isequal(f.funPart, g.funPart)
        return false
    end

    # Simplify f and g:
    f = simplifyDeltas(f)
    g = simplifyDeltas(g)
    # (In MATLAB, f.deltaLoc errors if f simplified to a CLASSICFUN; here a
    # CLASSICFUN has no delta functions.)
    fLoc, fMag = _df_deltadata(f)
    gLoc, gMag = _df_deltadata(g)

    # Test sizes and values of deltaLoc and deltaMag fields:
    if length(fLoc) != length(gLoc)
        return false
    end
    if any(abs.(fLoc .- gLoc) .> proximityTol)
        return false
    end
    if size(fMag) != size(gMag)
        return false
    end
    if any(abs.(fMag .- gMag) .> deltaTol)
        return false
    end
    return true
end
# isequal(f, []) / isequal([], f):
Base.isequal(f::DeltaFun, g::AbstractArray) = isempty(f) && isempty(g)
Base.isequal(g::AbstractArray, f::DeltaFun) = isequal(f, g)

_df_deltadata(f::DeltaFun) = (f.deltaLoc, f.deltaMag)
_df_deltadata(f) = (Float64[], zeros(0, 0))

"""Port of @deltafun/isfinite.m: false if `f` has nontrivial delta functions."""
function Base.isfinite(f::DeltaFun)
    # Check the smooth part:
    if f.funPart !== nothing && mtrue(.!(isfinite(f.funPart)))
        return false
    end

    # Smooth part is finite, check the distributional part:
    if isempty(f.deltaLoc) || isempty(f.deltaMag)
        return true
    end

    # Get the tolerance:
    pref = chebfunpref()
    deltaTol = pref.deltaPrefs.deltaTol

    return mtrue(mmax(abs.(f.deltaMag)) .< deltaTol)
end

"""Port of @deltafun/isinf.m."""
Base.isinf(f::DeltaFun) = !isfinite(f)

"""Port of @deltafun/isnan.m: NaN values in the funPart."""
Base.isnan(f::DeltaFun) = f.funPart === nothing ? false : isnan(f.funPart)

"""Port of @deltafun/isreal.m."""
function Base.isreal(f::DeltaFun)
    # Check if the funPart is real:
    if f.funPart !== nothing && !isreal(f.funPart)
        return false
    end
    # Check the delta functions:
    return isreal(f.deltaMag)
end

"""Port of @deltafun/issing.m: true if the funPart is built on a SingFun."""
issing(f::DeltaFun) = f.funPart === nothing ? false : (issing(f.funPart) ? true : false)

"""Port of @deltafun/iszero.m."""
function Base.iszero(f::DeltaFun)
    # Empty DELTAFUN is considered as a zero DELTAFUN:
    isempty(f) && return true

    if f.funPart !== nothing && !iszero(f.funPart)
        return false
    end

    if isempty(f.deltaLoc) || isempty(f.deltaMag)
        return true
    end

    pref = chebfunpref()
    deltaTol = pref.deltaPrefs.deltaTol
    return mmaximum(vec(abs.(f.deltaMag))) < deltaTol
end

"""Port of @deltafun/length.m: length of the funPart."""
Base.length(f::DeltaFun) = f.funPart === nothing ? 0 : length(f.funPart)

"""Port of @deltafun/size.m: size of the funPart."""
Base.size(f::DeltaFun) = f.funPart === nothing ? (0, 0) : size(f.funPart)
Base.size(f::DeltaFun, d::Integer) = f.funPart === nothing ? 0 : size(f.funPart, d)

"""Port of @deltafun/domain.m."""
domain(f::DeltaFun) = get(f.funPart, :domain)

"""
    get(f::DeltaFun, prop)

Port of @deltafun/get.m.  `prop` is a field name (`:funPart`, `:deltaMag`,
`:deltaLoc`), `:deltas` (the matrix `[deltaLoc'; deltaMag]`), or any property
of the funPart.
"""
function get(f::DeltaFun, prop::Union{Symbol,AbstractString})
    p = Symbol(prop)
    if p in (:funPart, :deltaMag, :deltaLoc)
        return getfield(f, p)
    elseif p === :deltas
        return [permutedims(f.deltaLoc); f.deltaMag]
    end
    return get(f.funPart, p)
end

# MATLAB subsref '.': fields, otherwise get(f, prop) (e.g. f.domain).
function Base.getproperty(f::DeltaFun, k::Symbol)
    if k === :funPart || k === :deltaMag || k === :deltaLoc
        return getfield(f, k)
    end
    return get(f, k)
end
Base.propertynames(::DeltaFun) = (:funPart, :deltaMag, :deltaLoc)

# MATLAB subsref '()': f(x) and f(x, 'left'/'right').  (f(x) for any Fun is
# defined in classicfun.)  F{s1,...,sk} (restriction) -> restrict(f, [s1,...]).
(f::DeltaFun)(x, lr) = feval(f, x, lr)
(f::DeltaFun)(x::ChebFun) = compose(x, f)

"""Port of @deltafun/lval.m."""
lval(f::DeltaFun) = lval(f.funPart)
"""Port of @deltafun/rval.m."""
rval(f::DeltaFun) = rval(f.funPart)

"""Port of @deltafun/chebcoeffs.m: Chebyshev coefficients of the funPart."""
chebcoeffs(f::DeltaFun, varargin...) = chebcoeffs(f.funPart, varargin...)

"""Port of @deltafun/normest.m."""
normest(f::DeltaFun) = normest(f.funPart)

"""Port of @deltafun/sample.m: `sample(f.funPart, ...)`."""
sample(f::DeltaFun, varargin...; kw...) = sample(f.funPart, varargin...; kw...)

"""
    mat2cell(f::DeltaFun, M=1, N=1)

Port of @deltafun/mat2cell.m: DeltaFuns are not array-valued, so this returns
`[f]` (a `Vector{Fun}`).
"""
function mat2cell(f::DeltaFun, varargin...)
    if any(v -> any(x -> x != 1, [v;]), varargin)
        cheb_error("CHEBFUN:DELTAFUN:mat2cell:inputs",
                   "DELTAFUN objects are not array-valued, so M and n must equal 1.")
    end
    return Fun[f]
end

"""
    dispData(f::DeltaFun)

Port of @deltafun/dispData.m: display data of the funPart (a vector) with an
entry `MStruct(name = "deltas", data = MStruct(deltaMag, deltaLoc))` appended
if `f` has delta functions.
"""
function dispData(f::DeltaFun)
    data = dispData(f.funPart)
    if anyDelta(f)
        deltaData = MStruct(name = "deltas",
                            data = MStruct(deltaMag = f.deltaMag, deltaLoc = f.deltaLoc))
        data = (data === nothing || (data isa AbstractArray && isempty(data))) ? Any[] :
               (data isa AbstractVector ? Vector{Any}(data) : Any[data])
        push!(data, deltaData)
    end
    return data
end

"""Port of @deltafun/fliplr.m (no effect)."""
fliplr(f::DeltaFun) = f

"""Port of @deltafun/transpose.m: DeltaFuns are not transposable."""
Base.transpose(f::DeltaFun) =
    cheb_error("CHEBFUN:DELTAFUN:transpose:notPossible", "DELTAFUN objects are not transposable.")
"""Port of @deltafun/ctranspose.m: DeltaFuns are not transposable."""
Base.adjoint(f::DeltaFun) =
    cheb_error("CHEBFUN:DELTAFUN:ctranspose:notPossible", "DELTAFUN objects are not transposable.")

"""Port of @deltafun/compose.m: composition with a DeltaFun is not supported."""
compose(f::DeltaFun, op, g = nothing, data = nothing, pref = nothing) =
    cheb_error("CHEBFUN:DELTAFUN:compose:notSupported",
               "Composition with DELTAFUN is not supported.")

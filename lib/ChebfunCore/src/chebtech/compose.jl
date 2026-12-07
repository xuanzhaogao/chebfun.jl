# compose for @chebtech, @chebtech1 and @chebtech2.

# Evaluate a compose op at a matrix of values (MATLAB `feval(op, V)`).
function _composeEval(op, V::AbstractMatrix)
    V = narrowreal(V)
    size(V, 2) == 1 && return evalop(op, vec(V))
    return floatmat(applyelem(op, V))
end
_composeEval(op::ChebTech, V::AbstractMatrix) = floatmat(feval(op, narrowreal(V)))
_composeEval(op, V::AbstractMatrix, W::AbstractMatrix) =
    floatmat(applyelem(op, narrowreal(V), narrowreal(W)))

_isemptyg(g) = g === nothing || (g isa AbstractArray && isempty(g)) || (g isa ChebTech && isempty(g))

"""
    compose(f::ChebTech, op, g=nothing, data=nothing, pref=nothing)

Port of @chebtech/compose.m with the @chebtech1/@chebtech2 overrides:

* `compose(f, op)` constructs `op(f)` (`op` applied elementwise to values);
* `compose(f, op, g)` constructs `op(f, g)`;
* `compose(f, g::ChebTech)` constructs `g(f)` (`f` must map into [-1, 1]).

The new chebtech is constructed adaptively by sampling `f` (and `g`) on the
Chebyshev grids (refinement functions `composeResample*`/`composeNested*`).
"""
function compose(f::ChebTech2, op, g = nothing, data = nothing, pref = nothing)
    pref = pref === nothing ? techPref(f) : techPref(ChebTech2, pref)
    data = data === nothing ? MStruct() : data
    nfuns = _isemptyg(g) ? 1 : 2
    g = nfuns == 1 ? nothing : g
    rf = pref.refinementFunction
    if !(rf isa Union{AbstractString,Symbol})
        refFunc = rf
    elseif String(rf) == "resampling"
        refFunc = nfuns == 1 ? ((op, values, pref) -> _composeResample1(ChebTech2, op, values, pref, f)) :
                  ((op, values, pref) -> _composeResample2(ChebTech2, op, values, pref, f, g))
    else
        refFunc = nfuns == 1 ? ((op, values, pref) -> _composeNested1(op, values, pref, f)) :
                  ((op, values, pref) -> _composeNested2(op, values, pref, f, g))
    end
    pref.refinementFunction = refFunc
    return _chebtech_compose(f, op, g, data, pref)
end

function compose(f::ChebTech1, op, g = nothing, data = nothing, pref = nothing)
    pref = pref === nothing ? techPref(f) : techPref(ChebTech1, pref)
    data = data === nothing ? MStruct() : data
    nfuns = _isemptyg(g) ? 1 : 2
    g = nfuns == 1 ? nothing : g
    rf = pref.refinementFunction
    if !(rf isa Union{AbstractString,Symbol})
        refFunc = rf
    else
        refFunc = nfuns == 1 ? ((op, values, pref) -> _composeResample1(ChebTech1, op, values, pref, f)) :
                  ((op, values, pref) -> _composeResample2(ChebTech1, op, values, pref, f, g))
    end
    pref.refinementFunction = refFunc
    return _chebtech_compose(f, op, g, data, pref)
end

# The generic @chebtech/compose.m.
function _chebtech_compose(f::ChebTech, op, g, data, pref)
    pref = techPref(typeof(f), pref)
    nfuns = _isemptyg(g) ? 1 : 2
    # Set some preferences:
    pref.minSamples = max(pref.minSamples, length(f))
    pref.chebfuneps = max(eps(), pref.chebfuneps)
    pref.sampleTest = false
    if nfuns == 2
        pref.minSamples = max(pref.minSamples, length(g))
    elseif op isa ChebTech
        # If OP is a CHEBTECH, we grab its length:
        if size(op, 2) > 1 && size(f, 2) > 1
            cheb_error("CHEBFUN:CHEBTECH:compose:arrval",
                       "Cannot compose two array-valued CHEBTECH objects.")
        end
        pref.minSamples = max(pref.minSamples, length(op))
    end
    if pref.refinementFunction isa Union{AbstractString,Symbol}
        # Make a new op handle evaluating f (and g) at the sample points:
        if nfuns == 1
            op0 = op
            op = VecOp(x -> _composeEval(op0, feval_mat(f, x)))
        else
            op0 = op
            op = VecOp(x -> _composeEval(op0, feval_mat(f, x), feval_mat(g, x)))
        end
    end
    # Make CHEBTECH object:
    return make(typeof(f), op, data, pref)
end

# Port of the subfunctions of @chebtech1/compose.m and @chebtech2/compose.m.
function _composeResample1(T, op, values, pref, f)
    n, giveUp = _resamplingSize(values, pref)
    giveUp && return values, true
    f = prolong(f, n)
    v1 = coeffs2vals(typeof(f), f.coeffs)
    if T === ChebTech2 && pref.extrapolate
        valuesTemp = _composeEval(op, v1[2:n-1, :])
        nans = fill(NaN, 1, size(valuesTemp, 2))
        return [nans; valuesTemp; nans], false
    end
    return _composeEval(op, v1), false
end

function _composeResample2(T, op, values, pref, f, g)
    n, giveUp = _resamplingSize(values, pref)
    giveUp && return values, true
    f = prolong(f, n)
    v1 = coeffs2vals(typeof(f), f.coeffs)
    g = prolong(g, n)
    v2 = coeffs2vals(typeof(g), g.coeffs)
    if T === ChebTech2 && pref.extrapolate
        valuesTemp = _composeEval(op, v1[2:n-1, :], v2[2:n-1, :])
        nans = fill(NaN, 1, size(valuesTemp, 2))
        return [nans; valuesTemp; nans], false
    end
    return _composeEval(op, v1, v2), false
end

function _composeNested1(op, values, pref, f)
    if isempty(values)
        # We're just starting out:
        return _composeResample1(ChebTech2, op, values, pref, f)
    end
    # We already have some values
    n = 2 * size(values, 1) - 1
    n > pref.maxLength && return values, true
    f = prolong(f, n)
    fvalues = coeffs2vals(typeof(f), f.coeffs)
    v1 = fvalues[2:2:end-1, :]
    newvals = _composeEval(op, v1)
    return _interleave(values, newvals, n), false
end

function _composeNested2(op, values, pref, f, g)
    if isempty(values)
        return _composeResample2(ChebTech2, op, values, pref, f, g)
    end
    n = 2 * size(values, 1) - 1
    n > pref.maxLength && return values, true
    f = prolong(f, n)
    fvalues = coeffs2vals(typeof(f), f.coeffs)
    v1 = fvalues[2:2:end-1, :]
    g = prolong(g, n)
    gvalues = coeffs2vals(typeof(g), g.coeffs)
    v2 = gvalues[2:2:end-1, :]
    newvals = _composeEval(op, v1, v2)
    return _interleave(values, newvals, n), false
end

# values(1:2:n,:) = values; values(2:2:end-1,:) = newvals
function _interleave(values, newvals, n)
    T = promote_type(eltype(values), eltype(newvals))
    out = Matrix{T}(undef, n, max(size(values, 2), size(newvals, 2)))
    out[1:2:n, :] .= values
    out[2:2:end-1, :] .= newvals
    return out
end

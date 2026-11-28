# Calculus for @chebfun (vertical-slice versions; owned by the
# chebfun-calculus port).

# ------------------------------------------------------------ calculus ------
"""Port of @chebfun/sum.m (definite integral over the whole domain)."""
function sum(f::ChebFun)
    isempty(f) && return 0.0
    out = sum(rowmat(sum(g)) for g in f.funs)
    out = f.isTransposed ? permutedims(out) : out
    return length(out) == 1 ? out[1] : out
end

"""Port of @chebfun/diff.m (smooth case)."""
function diff(f::ChebFun, n::Integer = 1)
    h = copy(f)
    h.funs = [diff(g, n) for g in f.funs]
    h.pointValues = chebfun_getValuesAtBreakpoints(h.funs, h.domain)
    return h
end

"""Port of @chebfun/cumsum.m (smooth case)."""
function cumsum(f::ChebFun)
    h = copy(f)
    funs = Vector{Fun}(undef, length(f.funs))
    rv = zeros(1, numColumns(f))
    for k in eachindex(f.funs)
        g = cumsum(f.funs[k])
        g = plus(g, rv .- rowmat(lval(g)))
        rv = rowmat(rval(g))
        funs[k] = g
    end
    h.funs = funs
    h.pointValues = chebfun_getValuesAtBreakpoints(funs, h.domain)
    return h
end

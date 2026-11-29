# Vertical-slice definitions of @chebfun queries and display that belong to the
# struct group (length, size, vscale, hscale, numColumns, isempty, ishappy,
# isreal, show); the struct group takes them over at the merge.  The rest of
# the former slice (constructor, feval, getValuesAtBreakpoints, merge, ...) was
# ported in full by the core group: see src/chebfun/core/ and
# src/chebfun/include_core.jl.

# ------------------------------------------------------------- queries ------
Base.isempty(f::ChebFun) = isempty(f.funs)
"""Number of columns of an array-valued chebfun."""
numColumns(f::ChebFun) = isempty(f) ? 0 : size(f.funs[1], 2)
function Base.length(f::ChebFun)
    isempty(f) && return 0
    return sum(length(g) for g in f.funs)
end
function Base.size(f::ChebFun)
    isempty(f) && return (0, 0)
    m = numColumns(f)
    return f.isTransposed ? (m, Inf) : (Inf, m)
end
Base.size(f::ChebFun, d::Integer) = size(f)[d]
hscale(f::ChebFun) = norm(f.domain, Inf) |> x -> isinf(x) ? 1.0 : x
function vscale(f::ChebFun)
    isempty(f) && return 0.0
    v = reduce((a, b) -> max.(a, b), [rowmat(vscale(g)) for g in f.funs])
    return length(v) == 1 ? v[1] : v
end
ishappy(f::ChebFun) = all(ishappy(g) for g in f.funs)
Base.isreal(f::ChebFun) = all(isreal(g) for g in f.funs) && isreal(f.pointValues)

# -------------------------------------------------------------- display -----
function Base.show(io::IO, f::ChebFun)
    if isempty(f)
        print(io, "empty chebfun")
        return
    end
    m = numColumns(f)
    s = f.isTransposed ? "row" : "column"
    nm = m > 1 ? "chebfun $s ($m smooth columns)" : "chebfun $s ($(length(f.funs)) smooth piece$(length(f.funs) > 1 ? "s" : ""))"
    println(io, nm)
    println(io, "       interval       length     endpoint values")
    for (k, g) in enumerate(f.funs)
        lv = rowmat(lval(g))
        rv = rowmat(rval(g))
        @printf(io, "[%9.2g,%9.2g]   %6d %12.2g %12.2g\n", g.domain[1], g.domain[2],
                length(g), real(lv[1]), real(rv[1]))
    end
    @printf(io, "vertical scale = %4.2g", maximum(rowmat(vscale(f))))
end


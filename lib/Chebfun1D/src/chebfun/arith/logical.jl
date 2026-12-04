# Port of @chebfun/and.m, or.m, not.m, xor.m, eq.m, ne.m, lt.m, le.m, gt.m,
# ge.m, any.m, all.m.
#
# The relational operators return piecewise-constant chebfuns with values 0
# and 1 (MATLAB `f == g`, `f < g`, ... -> Julia `eq(f, g)`, `lt(f, g)`, ...
# or the dotted operators `f .== g`, `f .< g`, ...).

# ---------------------------------------------------------------- and / or --
for (fn, op, nm) in ((:and, :&, "and"), (:or, :|, "or"))
    @eval begin
        @doc $("""
            $(fn)(f, g)    /  f $(op) g

        Port of @chebfun/$(nm).m: logical $(uppercase(nm)) of two chebfuns (a
        chebfun which is 1 where `f $(op == :& ? "and" : "or") g` is nonzero and 0
        elsewhere).  Breakpoints are introduced at the roots of `f` and `g`.
        """)
        function $fn(f::ChebFun, g::ChebFun)
            # Empty check:
            if isempty(f) || isempty(g)
                return ChebFun()
            end
            # Dimension and domain checks:
            if size(f) != size(g)
                cheb_error($("CHEBFUN:CHEBFUN:$(nm):dims"), "Dimensions of f and g must agree.")
            elseif !domainCheck(f, g)
                cheb_error($("CHEBFUN:CHEBFUN:$(nm):doms"), "Domains of f and g must agree.")
            end
            # Add breaks at the roots of f and g:
            f = addBreaksAtRoots(f)
            g = addBreaksAtRoots(g)
            # Overlap the domains:
            f, g = overlap(f, g)
            # Apply to each FUN and to the pointValues:
            h = copy(f)
            h.funs = [$fn(f.funs[k], g.funs[k]) for k in eachindex(h.funs)]
            h.pointValues = Float64.($op.(f.pointValues .!= 0, g.pointValues .!= 0))
            # Merge the result:
            return merge(h)
        end
        $op(f::ChebFun, g::ChebFun) = $fn(f, g)
    end
end

"""
    not(f)    /  !f

Port of @chebfun/not.m: logical NOT of a chebfun (1 where `f` is zero, 0
elsewhere).  Breakpoints are introduced at the roots of `f`.
"""
function not(f::ChebFun)
    # Add breaks at the roots:
    f = addBreaksAtRoots(f)
    # Tolerance:
    vs = rowmat(vscale(f))
    vs = map(v -> v < eps() ? 1.0 : v, vs)
    tol = eps() .* vs
    # Apply to each FUN:
    f = copy(f)
    f.funs = [not(fk) for fk in f.funs]
    f.pointValues = Float64.(abs.(f.pointValues) .< tol)
    return f
end
!(f::ChebFun) = not(f)

"""
    xor(f, g)

Port of @chebfun/xor.m: logical EXCLUSIVE OR, `or(f, g) & !and(f, g)`.
"""
xor(F::ChebFun, G::ChebFun) = and(or(F, G), not(and(F, G)))

# ---------------------------------------------------------- relational ops --

# Values of the FUNs at their right endpoints (MATLAB get(h, 'rval-local')
# for a scalar-valued chebfun).
_logical_rvals(h::ChebFun) = [rowmat(rval(hk))[1] for hk in h.funs]

# Array-valued check of eq/ne/lt/le (MATLAB min(size(f)) > 1).
_logical_isarray(f::ChebFun) = minimum(size(f)) > 1
_logical_isarray(f::Quasimatrix) = numColumns(f) > 1
_logical_isarray(f::Number) = false
_logical_isarray(f::AbstractArray) = minimum(size(f)) > 1

const _LogicalArg = Union{AbstractChebfun,Number}

"""
    eq(f, g)   /  f .== g

Port of @chebfun/eq.m: a chebfun which is 1 where `f == g` and 0 elsewhere
(`f` and `g` are scalar-valued chebfuns or scalars, with at least one
chebfun).
"""
eq(f::AbstractChebfun, g::_LogicalArg) = _chebfun_eq(f, g)
eq(f::Number, g::AbstractChebfun) = _chebfun_eq(f, g)

function _chebfun_eq(f, g)
    if _arith_isempty(f)
        return f
    elseif _arith_isempty(g)
        return g
    end
    if _logical_isarray(f) || _logical_isarray(g)
        cheb_error("CHEBFUN:CHEBFUN:eq:array",
                   "== does not support array-valued CHEBFUN objects.")
    end
    # Find where f - g is zero:
    h = copy(sign(minus(f, g)))
    vals = _logical_rvals(h)
    funs = collect(Fun, h.funs)
    for k in eachindex(funs)
        if vals[k] == 0
            funs[k] = plus(1, mtimes(0, funs[k]))
        else
            funs[k] = mtimes(0, funs[k])
        end
    end
    h.funs = funs
    # Fix the pointValues:
    pv = copy(h.pointValues)
    ind = .!isnan.(pv)
    pv[ind] = Float64.(pv[ind] .== 0)
    h.pointValues = pv
    return merge(h)
end

"""
    ne(f, g)   /  f .!= g

Port of @chebfun/ne.m: a chebfun which is 1 where `f != g` and 0 elsewhere.
"""
ne(f::AbstractChebfun, g::_LogicalArg) = _chebfun_ne(f, g)
ne(f::Number, g::AbstractChebfun) = _chebfun_ne(f, g)

function _chebfun_ne(f, g)
    if _arith_isempty(f)
        return f
    elseif _arith_isempty(g)
        return g
    end
    if _logical_isarray(f) || _logical_isarray(g)
        cheb_error("CHEBFUN:CHEBFUN:ne:array",
                   "~= does not support array-valued CHEBFUN objects.")
    end
    h = copy(sign(minus(f, g)))
    vals = _logical_rvals(h)
    funs = collect(Fun, h.funs)
    for k in eachindex(funs)
        if vals[k] != 0
            funs[k] = plus(1, mtimes(0, funs[k]))
        end
    end
    h.funs = funs
    # MATLAB: h.pointValues = double(logical(h.pointValues(~isnan(...)))),
    # which drops the NaN entries (leaving a shorter vector).  Here NaN
    # entries (f - g undefined, e.g. Inf - Inf) are set to 0 instead, keeping
    # one value per breakpoint.
    pv = copy(h.pointValues)
    ind = .!isnan.(pv)
    pv[ind] = Float64.(pv[ind] .!= 0)
    pv[.!ind] .= 0
    h.pointValues = pv
    return merge(h)
end

"""
    lt(f, g)   /  f .< g

Port of @chebfun/lt.m: a chebfun which is 1 where `f < g` and 0 elsewhere.
"""
lt(f::AbstractChebfun, g::_LogicalArg) = _chebfun_lt(f, g)
lt(f::Number, g::AbstractChebfun) = _chebfun_lt(f, g)

function _chebfun_lt(f, g)
    if _arith_isempty(f)
        return f
    elseif _arith_isempty(g)
        return g
    end
    if _logical_isarray(f) || _logical_isarray(g)
        cheb_error("CHEBFUN:CHEBFUN:lt:array",
                   "< does not support array-valued CHEBFUN objects.")
    end
    h = copy(heaviside(minus(g, f)))
    vals = _logical_rvals(h)
    funs = collect(Fun, h.funs)
    for k in eachindex(funs)
        if vals[k] == 0.5
            funs[k] = mtimes(0, funs[k])
        end
    end
    h.funs = funs
    pv = copy(h.pointValues)
    pv[pv .== 0.5] .= 0
    h.pointValues = pv
    return merge(h)
end

"""
    le(f, g)   /  f .<= g

Port of @chebfun/le.m: a chebfun which is 1 where `f <= g` and 0 elsewhere.
"""
le(f::AbstractChebfun, g::_LogicalArg) = _chebfun_le(f, g)
le(f::Number, g::AbstractChebfun) = _chebfun_le(f, g)

function _chebfun_le(f, g)
    if _arith_isempty(f)
        return f
    elseif _arith_isempty(g)
        return g
    end
    if _logical_isarray(f) || _logical_isarray(g)
        cheb_error("CHEBFUN:CHEBFUN:le:array",
                   "<= does not support array-valued CHEBFUN objects.")
    end
    h = copy(heaviside(minus(g, f)))
    vals = _logical_rvals(h)
    funs = collect(Fun, h.funs)
    for k in eachindex(funs)
        if vals[k] == 0.5
            funs[k] = plus(1, mtimes(0, funs[k]))
        end
    end
    h.funs = funs
    pv = copy(h.pointValues)
    pv[pv .== 0.5] .= 1
    h.pointValues = pv
    return merge(h)
end

"""
    gt(f, g)   /  f .> g

Port of @chebfun/gt.m: `lt(g, f)`.
"""
gt(f::AbstractChebfun, g::_LogicalArg) = lt(g, f)
gt(f::Number, g::AbstractChebfun) = lt(g, f)

"""
    ge(f, g)   /  f .>= g

Port of @chebfun/ge.m: `le(g, f)`.
"""
ge(f::AbstractChebfun, g::_LogicalArg) = le(g, f)
ge(f::Number, g::AbstractChebfun) = le(g, f)

# --------------------------------------------------------------- any / all --
# MATLAB any/all of a FUN or of a matrix as a 1 x m Bool matrix.
_logical_boolrow(v::Bool) = fill(v, 1, 1)
_logical_boolrow(v::Number) = fill(v != 0, 1, 1)
_logical_boolrow(v::AbstractArray) = reshape([x != 0 for x in v], 1, :)
_logical_out(a::AbstractMatrix) = length(a) == 1 ? a[1] : a

"""
    any(f, dim=1)

Port of @chebfun/any.m: `any(f)` (dim = 1) is true if `f` is not identically
zero (one value per column for array-valued chebfuns); `any(f, 2)` returns a
chebfun which is 1 where any of the columns of `f` is nonzero.
"""
function any(f::ChebFun, dim::Integer = 1)
    if dim != 1 && dim != 2
        cheb_error("CHEBFUN:CHEBFUN:any:dim", "DIM input must be 1 or 2.")
    end
    isTransposed = f.isTransposed
    if isTransposed
        f = transpose(f)
        dim = mod(dim, 2) + 1      # Maps 1 to 2 and 2 to 1.
    end
    if dim == 1
        a = _any_anyDim1(f)        # ANY() down the columns (continuous dimension).
        a = isTransposed ? permutedims(a) : a
        return _logical_out(a)
    else
        a = _any_anyDim2(f)        # ANY() across the rows (discrete dimension).
        return isTransposed ? transpose(a) : a
    end
end

function _any_anyDim1(f::ChebFun)
    # (MATLAB any([]) is false.)
    isempty(f) && return fill(false, 1, 1)
    # (MATLAB any ignores NaNs.)
    a = reshape([any(x -> x != 0 && !isnan(x), view(f.pointValues, :, j)) for j in axes(f.pointValues, 2)], 1, :)
    k = 1
    while !all(a) && k <= length(f.funs)
        a = a .| _logical_boolrow(any(f.funs[k]))
        k += 1
    end
    return a
end

function _any_anyDim2(f::ChebFun)
    isempty(f) && return f
    # Zero out the small pointValues:
    f = thresholdBreakpointValues(f)
    # Add breaks at the roots of f:
    a = copy(addBreaksAtRoots(f))
    a.funs = [any(ak, 2) for ak in a.funs]
    a.pointValues = Float64.(reshape([any(x -> x != 0 && !isnan(x), view(a.pointValues, i, :))
                                      for i in axes(a.pointValues, 1)], :, 1))
    return merge(a)
end

"""
    all(f)

Port of @chebfun/all.m: true if `f` has no zeros in its domain (one value per
column for array-valued chebfuns).
"""
function all(f::ChebFun)
    tol = rowmat(vscale(f)) .* eps()
    a = reshape([all(view(abs.(f.pointValues) .> tol, :, j)) for j in axes(f.pointValues, 2)], 1, :)
    if any(a)
        r = roots(f, "nojump")
        if isempty(r)
            return _logical_out(a)
        end
        r = r isa AbstractVector ? reshape(collect(r), :, 1) : Matrix(r)
        noRoots = reshape([all(isnan, view(r, :, j)) for j in axes(r, 2)], 1, :)
        a = a .& noRoots
    end
    return _logical_out(a)
end

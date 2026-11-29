# Port of @chebfun/abs.m, sign.m, heaviside.m.

"""
    abs(F, pref=chebfunpref())

Port of @chebfun/abs.m: absolute value of a chebfun.  Breakpoints are
introduced at the roots of `F` (where `abs(F)` is not smooth), and the
result is simplified.
"""
function abs(F::AbstractChebfun, pref = nothing)
    # Trivial case:
    isempty(F) && return F
    pref = _arith_pref(pref)
    return _arith_map(f -> _abs_columnAbs(f, pref), F)
end

function _abs_columnAbs(f::ChebFun, pref)
    # Add breaks at the appropriate roots of f:
    g = addBreaksAtRoots(f, pref)
    g = copy(g)
    # Call ABS on each of the FUNs:
    g.funs = [abs(gk) for gk in g.funs]
    # Take the absolute value of the pointValues:
    g.pointValues = abs.(g.pointValues)
    # Simplify:
    return simplify(g, pref)
end

"""
    sign(F, pref=chebfunpref())

Port of @chebfun/sign.m: the signum of a chebfun (`F ./ abs(F)`, 0 where
`F = 0`).  Breakpoints are introduced at the roots of `F`; the result is
piecewise constant and merged.
"""
function sign(F::AbstractChebfun, pref = nothing)
    # Trivial case:
    isempty(F) && return F
    pref = _arith_pref(pref)
    return _arith_map(f -> _sign_signColumn(f, pref), F)
end

function _sign_signColumn(f::ChebFun, pref)
    # Add breaks at the appropriate roots of f:
    g = addBreaksAtRoots(f, pref)
    g = copy(g)
    # Call SIGN() on each of the FUNs:
    g.funs = [sign(gk, pref) for gk in g.funs]
    # Compute the new pointValues:
    g.pointValues = sign.(g.pointValues)
    # Merge to remove unnecessary breakpoints:
    return merge(g, pref)
end

"""
    heaviside(f)

Port of @chebfun/heaviside.m: `0.5*(sign(f) + 1)`, i.e. 0 where `f < 0`, 1
where `f > 0` and 1/2 where `f = 0`.
"""
heaviside(f::AbstractChebfun) = mtimes(0.5, plus(sign(f), 1))

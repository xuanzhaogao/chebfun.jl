# Port of @chebfun/plus.m, minus.m, uminus.m, uplus.m.

"""
    plus(f, g)      /  f + g  /  f .+ g

Port of @chebfun/plus.m.  `f + g` adds the chebfun `f` and the chebfun or
scalar/row vector `g` (scalar expansion in either argument is supported for
array-valued chebfuns: `f + [1 2 3]`).  Either argument may be a quasimatrix.
If one argument uses a periodic technology and the other does not, the
periodic one is converted to the technology of the other first.
"""
function plus(f::AbstractChebfun, g::AbstractChebfun)
    if isempty(f)                     # empty CHEBFUN + CHEBFUN
        return f
    elseif isempty(g)                 # CHEBFUN + empty CHEBFUN
        return ChebFun()
    end
    if xor(_arith_istrans(f), _arith_istrans(g))
        cheb_error("CHEBFUN:CHEBFUN:plus:matdim",
                   "Matrix dimensions must agree. (One input is transposed).")
    end
    dimCheck(f, g)
    if f isa ChebFun && g isa ChebFun
        # Convert to the non-periodic technology if needed:
        if !isPeriodicTech(f.funs[1]) && isPeriodicTech(g.funs[1])
            g = chebfun(g, g.domain, "tech", get(f.funs[1], :tech))
        elseif isPeriodicTech(f.funs[1]) && !isPeriodicTech(g.funs[1])
            f = chebfun(f, f.domain, "tech", get(g.funs[1], :tech))
        end
        # Overlap the domains:
        f, g = overlap(f, g)
        f = copy(f)
        # Add the pointValues:
        f.pointValues = f.pointValues .+ g.pointValues
        # Add the FUNs:
        f.funs = [plus(f.funs[k], g.funs[k]) for k in eachindex(f.funs)]
        return thresholdBreakpointValues(f)
    end
    # QUASIMATRIX case:
    fc = cheb2cell(f)
    gc = cheb2cell(g)
    if length(fc) == 1
        h = [plus(fc[1], gc[k]) for k in eachindex(gc)]
    elseif length(gc) == 1
        h = [plus(fc[k], gc[1]) for k in eachindex(fc)]
    else
        h = [plus(fc[k], gc[k]) for k in eachindex(fc)]
    end
    return _arith_fromcols(h)
end

function plus(f::ChebFun, g::_CFNum)
    if isempty(g)                     # CHEBFUN + []
        return ChebFun()
    end
    isempty(f) && return f
    # (In MATLAB a column vector g is transposed for a row CHEBFUN; Julia
    # vectors are always interpreted as rows.)
    g = _arith_row(g)
    f = copy(f)
    f.funs = [plus(fk, g) for fk in f.funs]
    # (Implicit expansion in f.pointValues and in g is done by broadcasting.)
    f.pointValues = f.pointValues .+ g
    return thresholdBreakpointValues(f)
end

function plus(f::Quasimatrix, g::_CFNum)
    isempty(g) && return ChebFun()
    numCols = _arith_numel(f)
    if _arith_isscalar(g)
        g = fill(_arith_scalar(g), numCols)
    elseif length(g) != numCols || minimum(size(g)) != 1
        cheb_error("CHEBFUN:CHEBFUN:plus:dims", "Matrix dimensions must agree.")
    end
    g = vec(collect(g))
    return Quasimatrix(ChebFun[plus(f.columns[k], g[k]) for k in 1:numCols])
end

plus(g::_CFNum, f::AbstractChebfun) = plus(f, g)       # ??? + CHEBFUN

"""
    minus(f, g)     /  f - g

Port of @chebfun/minus.m: `plus(f, uminus(g))`.
"""
minus(f::AbstractChebfun, g::AbstractChebfun) = plus(f, uminus(g))
minus(f::AbstractChebfun, g::_CFNum) = plus(f, -g)
minus(f::_CFNum, g::AbstractChebfun) = plus(f, uminus(g))

"""
    uminus(f)       /  -f

Port of @chebfun/uminus.m.
"""
function uminus(F::ChebFun)
    isempty(F) && return F
    F = copy(F)
    F.pointValues = -F.pointValues
    F.funs = [uminus(g) for g in F.funs]
    return F
end
uminus(F::Quasimatrix) = _arith_map(uminus, F)

"""
    uplus(f)        /  +f

Port of @chebfun/uplus.m (returns `f`).
"""
uplus(F::AbstractChebfun) = F

# Julia operators with MATLAB meaning.
+(f::AbstractChebfun, g::AbstractChebfun) = plus(f, g)
+(f::AbstractChebfun, g::_CFNum) = plus(f, g)
+(f::_CFNum, g::AbstractChebfun) = plus(f, g)
+(f::AbstractChebfun) = uplus(f)
-(f::AbstractChebfun, g::AbstractChebfun) = minus(f, g)
-(f::AbstractChebfun, g::_CFNum) = minus(f, g)
-(f::_CFNum, g::AbstractChebfun) = minus(f, g)
-(f::AbstractChebfun) = uminus(f)

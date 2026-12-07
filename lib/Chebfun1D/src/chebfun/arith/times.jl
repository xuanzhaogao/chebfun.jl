# Port of @chebfun/times.m and mtimes.m.

"""
    times(f, g)     /  f .* g

Port of @chebfun/times.m: pointwise multiplication of chebfuns, or of a
chebfun and a scalar (or a row vector, one entry per column).  Either
argument may be a quasimatrix.
"""
function times(f::AbstractChebfun, g::AbstractChebfun)
    if isempty(g)                     # CHEBFUN * []
        return ChebFun()
    elseif isempty(f)                 # empty CHEBFUN * CHEBFUN
        return f
    end
    if xor(_arith_istrans(f), _arith_istrans(g))
        cheb_error("CHEBFUN:CHEBFUN:times:matdim",
                   "Matrix dimensions must agree. (One input is transposed).")
    end
    dimCheck(f, g)
    if f isa ChebFun && g isa ChebFun
        # Keep a periodic conversion's constructor out of product inference.
        if !isPeriodicTech(f.funs[1]) && isPeriodicTech(g.funs[1])
            g = Base.inferencebarrier(chebfun)(g, g.domain, "tech", get(f.funs[1], :tech))::ChebFun
        elseif isPeriodicTech(f.funs[1]) && !isPeriodicTech(g.funs[1])
            f = Base.inferencebarrier(chebfun)(f, f.domain, "tech", get(g.funs[1], :tech))::ChebFun
        end
        # Overlap the domains:
        f, g = overlap(f, g)::Tuple{ChebFun,ChebFun}
        f = copy(f)
        # Multiply the FUNs:
        left, right = f.funs, g.funs
        f.funs = [times(left[k], right[k]) for k in eachindex(left)]
        # Multiply the pointValues:
        f.pointValues = f.pointValues .* g.pointValues
        return thresholdBreakpointValues(f)
    end
    # QUASIMATRIX case:
    fc = cheb2cell(f)
    gc = cheb2cell(g)
    if length(fc) == 1
        h = [times(fc[1], gc[k]) for k in eachindex(gc)]
    elseif length(gc) == 1
        h = [times(fc[k], gc[1]) for k in eachindex(fc)]
    else
        h = [times(fc[k], gc[k]) for k in eachindex(fc)]
    end
    return _arith_fromcols(h)
end

function times(f::ChebFun, g::_CFNum)
    if isempty(g)                     # CHEBFUN * []
        return ChebFun()
    elseif isempty(f)
        return f
    end
    g = _arith_row(g)
    f = copy(f)
    f.funs = [times(fk, g) for fk in f.funs]
    # (bsxfun(@times, pointValues, g) for numel(g) > 1.)
    f.pointValues = f.pointValues .* g
    return thresholdBreakpointValues(f)
end

function times(f::Quasimatrix, g::_CFNum)
    isempty(g) && return ChebFun()
    if !_arith_isscalar(g)
        cheb_error("CHEBFUN:CHEBFUN:times:dim", "Matrix dimensions must agree.")
    end
    c = _arith_scalar(g)
    return Quasimatrix(ChebFun[times(fk, c) for fk in f.columns])
end

# ??? * CHEBFUN
function times(f::_CFNum, g::AbstractChebfun)
    if !_arith_istrans(g)
        return times(g, f)
    else
        return transpose(times(transpose(g), f isa Number ? f : permutedims(f)))
    end
end

"""
    mtimes(f, g)    /  f * g

Port of @chebfun/mtimes.m (MATLAB `*`):

* chebfun * scalar, scalar * chebfun: pointwise scaling;
* chebfun * chebfun with the same orientation: pointwise product (`times`);
* row chebfun * column chebfun: inner product (`innerProduct(conj(f), g)`);
* column chebfun * row chebfun: outer product (a CHEBFUN2,
  `chebfun2_outerProduct(f, g)`);
* chebfun * matrix: linear combination of columns (`size(A, 1)` must equal
  the number of columns of `f`).
"""
function mtimes(f::AbstractChebfun, g::AbstractChebfun)
    if isempty(f) || isempty(g)       # [] * CHEBFUN or CHEBFUN * []
        return ChebFun()
    end
    fIsTrans = _arith_istrans(f)
    gIsTrans = _arith_istrans(g)
    if fIsTrans == gIsTrans
        try
            return times(f, g)
        catch ME
            if ME isa ChebfunError && ME.identifier == "CHEBFUN:SINGFUN:cancelExponent:arrayvalued"
                return times(quasimatrix(f), quasimatrix(g))
            end
            rethrow()
        end
    elseif fIsTrans && !gIsTrans      # Row times column.
        return innerProduct(conj(f), g)
    else                              # Column times row.
        return _chebfun_multivariate_factories[].chebfun2_outerProduct(f, g)
    end
end

function mtimes(f::AbstractChebfun, g::_CFNum)
    if isempty(f) || isempty(g)
        return ChebFun()
    end
    if _arith_isscalar(g)
        return times(f, _arith_scalar(g))
    end
    gm = g isa AbstractVector ? reshape(collect(g), :, 1) : Matrix(g)
    if size(gm, 1) != size(f, 2)
        cheb_error("CHEBFUN:CHEBFUN:mtimes:dims", "Matrix dimensions must agree.")
    end
    if f isa ChebFun
        f = copy(f)
        f.funs = [mtimes(fk, gm) for fk in f.funs]
        f.pointValues = f.pointValues * gm
        return f
    end
    # Quasimatrix:
    numCols = _arith_numel(f)
    if _arith_istrans(f)
        gm = permutedims(gm)
    end
    s = mtimes(f.columns[1], gm[1:1, :])
    for k in 2:numCols
        s = plus(s, times(f.columns[k], gm[k:k, :]))
    end
    return s
end

# double * CHEBFUN
function mtimes(f::_CFNum, g::AbstractChebfun)
    if isempty(f) || isempty(g)
        return ChebFun()
    end
    ft = f isa Number ? f : (f isa AbstractVector ? permutedims(collect(f)) : permutedims(f))
    return transpose(mtimes(transpose(g), ft))
end

*(f::AbstractChebfun, g::AbstractChebfun) = mtimes(f, g)
*(f::AbstractChebfun, c::_CFNum) = mtimes(f, c)
*(c::_CFNum, f::AbstractChebfun) = mtimes(c, f)

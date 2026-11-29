# Port of @chebfun/power.m, mpower.m, sqrt.m, realpow.m, realsqrt.m, pow2.m.

"""
    power(f, b, pref=chebfunpref())   /  f .^ b

Port of @chebfun/power.m: `f .^ b` for a chebfun `f` and a scalar (or
vector) `b`, `b .^ f` for a scalar `b`, or `f .^ g` for two chebfuns.  For
general (non-integer or negative) powers, breakpoints are introduced at the
roots of `f` and singularities are represented with SINGFUNs.
"""
power(f::AbstractChebfun, b::AbstractChebfun, pref = nothing) = _power(f, b, pref)
power(f::AbstractChebfun, b::_CFNum, pref = nothing) = _power(f, b, pref)
power(f::_CFNum, b::AbstractChebfun, pref = nothing) = _power(f, b, pref)

function _power(f, b, pref)
    # Trivial empty case:
    if _arith_isempty(f) || _arith_isempty(b)
        return ChebFun()
    end
    pref = _arith_pref(pref)

    if f isa AbstractChebfun && b isa AbstractChebfun
        dimCheck(f, b)
        if f isa ChebFun && b isa ChebFun
            return _power_columnPower(f, b, pref)
        end
        fc = mat2cell(f)
        bc = mat2cell(b)
        if length(fc) == 1
            return _arith_fromcols([_power_columnPower(fc[1], bc[k], pref) for k in eachindex(bc)])
        elseif length(bc) == 1
            return _arith_fromcols([_power_columnPower(fc[k], bc[1], pref) for k in eachindex(fc)])
        else
            return _arith_fromcols([_power_columnPower(fc[k], bc[k], pref) for k in eachindex(fc)])
        end
    elseif f isa AbstractChebfun
        numColsF = numColumns(f)
        numelF = _arith_numel(f)
        bv = b isa Number ? [b] : vec(collect(b))
        numelB = length(bv)
        if numColsF == 1
            g = _arith_fromcols([_power_columnPower(f, bv[k], pref) for k in 1:numelB])
            return quasi2cheb(g)
        elseif numelB == 1
            if f isa ChebFun
                return _power_columnPower(f, bv[1], pref)
            else
                return _arith_fromcols([_power_columnPower(_arith_col(f, k), bv[1], pref)
                                        for k in 1:numelF])
            end
        elseif numelB == numColsF
            fc = mat2cell(f)
            return _arith_fromcols([_power_columnPower(fc[k], bv[k], pref) for k in 1:numColsF])
        else
            cheb_error("CHEBFUN:CHEBFUN:power:dim", "Chebfun quasimatrix dimensions must agree.")
        end
    else
        numColsB = numColumns(b)
        fv = f isa Number ? [f] : vec(collect(f))
        numelF = length(fv)
        numelB = _arith_numel(b)
        if numColsB == 1
            g = _arith_fromcols([_power_columnPower(fv[k], b, pref) for k in 1:numelF])
            return quasi2cheb(g)
        elseif numelF == 1
            if numelB == 1
                return _power_columnPower(fv[1], b, pref)
            else
                bc = mat2cell(b)
                return _arith_fromcols([_power_columnPower(fv[1], bc[k], pref) for k in 1:numelB])
            end
        elseif numelF == numColsB
            bc = mat2cell(b)
            g = _arith_fromcols([_power_columnPower(fv[k], bc[k], pref) for k in 1:numColsB])
            if numelB == 1
                g = quasi2cheb(g)
            end
            return g
        else
            cheb_error("CHEBFUN:CHEBFUN:power:dim", "Chebfun quasimatrix dimensions must agree.")
        end
    end
end

# MATLAB `round(b) == b`.
_power_isint(b::Number) = mround(b) == b

function _power_columnPower(f, b, pref)
    if f isa AbstractChebfun && b isa AbstractChebfun
        # Chebfun .^ Chebfun
        if isPeriodicTech(f) && !isPeriodicTech(b)
            # Convert f to a chebfun with the default (non-periodic) tech.
            f = chebfun(f)
        end
        return compose(f, mpower, b, pref)
    elseif f isa AbstractChebfun
        # Chebfun .^ constant
        if b == 0                                    # Trivial case
            vals = ones(1, numColumns(f))
            return chebfun(vals, f.domain[[1, end]])
        elseif b == 1                                # Identity
            return f
        elseif b == 2                                # Square
            return times(f, f)
        elseif isreal(b) && real(b) > 0 && _power_isint(b)   # Positive integer
            if issing(f)
                g = copy(f)
                g.funs = [power(fk, b) for fk in f.funs]
                g.pointValues = mpower(g.pointValues, b)
                return g
            else
                bb = b
                return compose(f, x -> mpower(x, bb))
            end
        else                                         # General case (SQRT is included)
            if numColumns(f) > 1
                fc = cheb2cell(f)
                return Quasimatrix(ChebFun[_power_columnPower(fc[k], b, pref) for k in eachindex(fc)])
            end
            # Add breaks at the appropriate roots of f:
            if isreal(f) || _power_isint(b)
                f = addBreaksAtRoots(f)
            else
                # Complex case: add breaks at the roots of the imaginary part.
                r = getRootsForBreaks(imag(f))
                f = addBreaks(f, r)
            end
            # Loop over each FUN:
            g = copy(f)
            g.funs = [power(fk, b) for fk in f.funs]
            g.pointValues = mpower(g.pointValues, b)
            return g
        end
    else
        # Constant .^ Chebfun
        ff = f
        return compose(b, x -> mpower(ff, x), pref)
    end
end

"""
    mpower(f, b)    /  f ^ b

Port of @chebfun/mpower.m: same as `power` (MATLAB `f^b`).
"""
mpower(f::AbstractChebfun, b::AbstractChebfun, args...) = power(f, b, args...)
mpower(f::AbstractChebfun, b::_CFNum, args...) = power(f, b, args...)
mpower(f::_CFNum, b::AbstractChebfun, args...) = power(f, b, args...)

^(f::AbstractChebfun, b::AbstractChebfun) = mpower(f, b)
^(f::AbstractChebfun, b::Number) = mpower(f, b)
^(f::AbstractChebfun, b::Integer) = mpower(f, b)
^(b::Number, f::AbstractChebfun) = mpower(b, f)

"""
    sqrt(f, pref=chebfunpref())

Port of @chebfun/sqrt.m: `power(f, 0.5)`.  Breakpoints are introduced at the
roots of `f`.
"""
function sqrt(f::AbstractChebfun, pref = nothing)
    isempty(f) && return f
    return power(f, 0.5, _arith_pref(pref))
end

"""
    realpow(X, Y)

Port of @chebfun/realpow.m: `X .^ Y`, with an error if the result is complex.
"""
function realpow(X, Y)
    Z = power(X, Y)
    if !isreal(Z)
        cheb_error("CHEBFUN:CHEBFUN:realpow:complexRes", "REALPOW produced complex result.")
    end
    return Z
end

"""
    realsqrt(X)

Port of @chebfun/realsqrt.m: square root of a chebfun with no negative
values (an error is thrown if the result is complex).
"""
function realsqrt(X::AbstractChebfun)
    if !isreal(X)
        cheb_error("CHEBFUN:CHEBFUN:realsqrt:complexRes", "REALSQRT produced complex result.")
    end
    R = sqrt(X)
    if normest(imag(R)) < 100 * maximum(eps() .* vscale(R))
        R = real(R)
    end
    if !isreal(R)
        cheb_error("CHEBFUN:CHEBFUN:realsqrt:complexRes", "REALSQRT produced complex result.")
    end
    return R
end

"""
    pow2(f)

Port of @chebfun/pow2.m: `2 .^ f`.
"""
pow2(f::AbstractChebfun) = power(2, f)

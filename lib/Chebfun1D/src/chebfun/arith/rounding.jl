# Port of @chebfun/floor.m, ceil.m, fix.m, round.m, mod.m, rem.m.

# Common skeleton of floor.m, fix.m and round.m: introduce breakpoints where
# f crosses the levels returned by `levels(range)` (shifted by `shift`), then
# apply `funop` to each FUN and `valop` to the pointValues, and merge.
function _rounding_apply(f::ChebFun, name::String, funop, valop, shift, upper)
    # Trivial case:
    isempty(f) && return f
    if !isfinite(f)
        msg = name == "floor" ? "Floor is not defined for functions which diverge to infinity." :
              "$(name)() is not defined for functions which diverge to infinity."
        cheb_error("CHEBFUN:CHEBFUN:$(name):inf", msg)
    end
    # Complex case:
    if !isreal(f)
        if isreal(mtimes(im, f))
            return mtimes(im, funop(imag(f)))
        else
            return plus(funop(real(f)), mtimes(im, funop(imag(f))))
        end
    end
    # Find all the integer crossings for f:
    mmvals = minandmax(f)[1]
    minf = minimum(mmvals[1, :])
    maxf = maximum(mmvals[2, :])
    rng = floor.([minf, maxf])
    for k in (rng[1]+1):(rng[2]+upper)
        if shift == 0
            f = plus(addBreaksAtRoots(minus(f, k)), k)
        else
            f = minus(plus(addBreaksAtRoots(plus(minus(f, k), shift)), k), shift)
        end
    end
    # Apply to each FUN:
    f = copy(f)
    f.funs = [funop(fk) for fk in f.funs]
    f.pointValues = valop.(f.pointValues)
    # Merge the result:
    return merge(f)
end

"""
    floor(f)

Port of @chebfun/floor.m: pointwise floor of a chebfun.  Breakpoints are
introduced at the integer crossings of `f`.  For complex `f`, the floor of
the real and imaginary parts are taken.
"""
Base.floor(f::ChebFun) = _rounding_apply(f, "floor", floor, floor, 0, 0)

"""
    ceil(f)

Port of @chebfun/ceil.m: `-floor(-f)`.
"""
function Base.ceil(f::ChebFun)
    if !isfinite(f)
        cheb_error("CHEBFUN:CHEBFUN:ceil:inf",
                   "Ceil is not defined for functions which diverge to infinity.")
    end
    return uminus(floor(uminus(f)))
end

"""
    fix(f)

Port of @chebfun/fix.m: pointwise rounding towards zero.  Breakpoints are
introduced at the integer crossings of `f`.
"""
fix(f::ChebFun) = _rounding_apply(f, "fix", fix, fix, 0, 0)

"""
    round(f)

Port of @chebfun/round.m: pointwise rounding to the nearest integer (ties
away from zero, as MATLAB).  Breakpoints are introduced where `f` crosses
half-integers.
"""
Base.round(f::ChebFun) = _rounding_apply(f, "round", round, mround, 0.5, 1)

"""
    mod(x, y)

Port of @chebfun/mod.m: `x - floor(x./y).*y` (chebfuns and/or scalars).
"""
function mod(x::AbstractChebfun, y::AbstractChebfun)
    n = floor(rdivide(x, y))
    return minus(x, times(n, y))
end
mod(x::AbstractChebfun, y::Number) = minus(x, times(floor(rdivide(x, y)), y))
mod(x::Number, y::AbstractChebfun) = minus(x, times(floor(rdivide(x, y)), y))

"""
    rem(x, y)

Port of @chebfun/rem.m: `x - fix(x./y).*y` (chebfuns and/or scalars).
"""
function rem(x::AbstractChebfun, y::AbstractChebfun)
    n = fix(rdivide(x, y))
    return minus(x, times(n, y))
end
rem(x::AbstractChebfun, y::Number) = minus(x, times(fix(rdivide(x, y)), y))
rem(x::Number, y::AbstractChebfun) = minus(x, times(fix(rdivide(x, y)), y))

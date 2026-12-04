# Port of the @chebfun elementary functions that are a single call of
# COMPOSE (sin.m, cos.m, ..., acosd.m, exp.m, expm1.m, erf*.m, gamma.m,
# sinc.m) and of log.m, log10.m, log2.m, log1p.m, reallog.m.
#
# All are `F = name(F, varargin) = compose(F, @name, varargin{:})` in
# MATLAB; the optional trailing argument is a preference (`sin(f, pref)`).
# Where MATLAB returns complex values for real arguments outside the domain
# of the real function (acos(2), log(-1), ...), the op is the MATLAB-semantics
# helper (`macos`, `mlog`, ...); functions which MATLAB evaluates exactly as
# openlibm use the MATLAB-exact helpers (`mexp`, `mtanh`, ...; DESIGN
# pitfall 28), so that sampled values and lengths equal MATLAB's.

# MATLAB degree-valued inverse functions with complex results outside the
# real domain.
_elementary_masind(x) = masin(x) * (180 / pi)
_elementary_macosd(x) = macos(x) * (180 / pi)
_elementary_masecd(x) = masec(x) * (180 / pi)
_elementary_macscd(x) = macsc(x) * (180 / pi)
_elementary_matand(x) = matan(x) * (180 / pi)
_elementary_macotd(x) = matan(1 / x) * (180 / pi)
# MATLAB's reciprocal functions (cot.m: 1./tan(x), ...) and acot = atan(1./x),
# acsch = asinh(1./x), with MATLAB-exact (openlibm) tan/tanh/sinh/cosh/atan.
_elementary_mcot(x) = 1 / mtan(x)
_elementary_msech(x) = 1 / mcosh(x)
_elementary_mcsch(x) = 1 / msinh(x)
_elementary_mcoth(x) = 1 / mtanh(x)
_elementary_macot(x) = matan(1 / x)
_elementary_macsch(x) = masinh(1 / x)

for (fn, op) in ((:sin, :sin), (:cos, :cos), (:tan, :mtan), (:sec, :sec), (:csc, :csc),
                 (:cot, :_elementary_mcot), (:sinh, :msinh), (:cosh, :mcosh), (:tanh, :mtanh),
                 (:sech, :_elementary_msech), (:csch, :_elementary_mcsch),
                 (:coth, :_elementary_mcoth),
                 (:asin, :masin), (:acos, :macos), (:atan, :matan), (:asec, :masec),
                 (:acsc, :macsc), (:acot, :_elementary_macot), (:asinh, :masinh),
                 (:acosh, :macosh), (:atanh, :matanh), (:asech, :masech),
                 (:acsch, :_elementary_macsch), (:acoth, :macoth),
                 (:sind, :sind), (:cosd, :cosd), (:tand, :tand), (:secd, :secd),
                 (:cscd, :cscd), (:cotd, :cotd), (:asind, :_elementary_masind),
                 (:acosd, :_elementary_macosd), (:atand, :_elementary_matand),
                 (:asecd, :_elementary_masecd), (:acscd, :_elementary_macscd),
                 (:acotd, :_elementary_macotd), (:exp, :mexp), (:expm1, :mexpm1),
                 (:erfcx, :erfcx), (:gamma, :mgamma))
    @eval begin
        @doc $("""
            $(fn)(F, pref=chebfunpref())

        Port of @chebfun/$(fn).m: `compose(F, $(fn))`, the $(fn) of a chebfun
        (MATLAB values, e.g. complex results outside the real domain).
        """)
        $fn(F::AbstractChebfun, args...) = compose(F, $op, args...)
    end
end

# erf, erfc, erfinv, erfcinv: real inputs only.
for (fn, op) in ((:erf, :merf), (:erfc, :erfc), (:erfinv, :merfinv), (:erfcinv, :merfcinv))
    @eval begin
        @doc $("""
            $(fn)(F, pref=chebfunpref())

        Port of @chebfun/$(fn).m: `compose(F, $(fn))` for a real chebfun `F`.
        """)
        function $fn(F::AbstractChebfun, args...)
            if !isreal(F)
                cheb_error($("CHEBFUN:CHEBFUN:$(fn):notreal"), "Input must be real.")
            end
            return compose(F, $op, args...)
        end
    end
end

# log, log10, log2, reallog: breakpoints at the roots of f.
for (fn, op) in ((:log, :mlog), (:log10, :mlog10), (:log2, :mlog2))
    @eval begin
        @doc $("""
            $(fn)(f, pref=chebfunpref())

        Port of @chebfun/$(fn).m: breakpoints are introduced at the roots of `f`
        (where the result is singular), then `compose(f, $(fn))`.  Negative
        values give complex results.
        """)
        function $fn(f::AbstractChebfun, pref = nothing)
            pref = _arith_pref(pref)
            # Add breaks at the roots:
            f = addBreaksAtRoots(f)
            # Call COMPOSE:
            return compose(f, $op, nothing, pref)
        end
    end
end

"""
    log1p(f, pref=chebfunpref())

Port of @chebfun/log1p.m: breakpoints are introduced at the roots of `f + 1`,
then `compose(f, log1p)`.
"""
function log1p(f::AbstractChebfun, pref = nothing)
    pref = _arith_pref(pref)
    # Add breaks at the roots of f + 1:
    f = addBreaks(f, getRootsForBreaks(plus(f, 1)))
    # Call COMPOSE:
    return compose(f, mlog1p, nothing, pref)
end

"""
    reallog(f, pref=chebfunpref())

Port of @chebfun/reallog.m: natural logarithm of a real chebfun; an error is
thrown if the result would be complex.
"""
function reallog(f::AbstractChebfun, pref = nothing)
    if !isreal(f)
        cheb_error("CHEBFUN:CHEBFUN:reallog:complex", "Reallog produced complex result.")
    end
    pref = _arith_pref(pref)
    # Add breaks at the roots:
    f = addBreaksAtRoots(f)
    # Call COMPOSE:
    return compose(f, mreallog, nothing, pref)
end

# Chebfun's sinc is sin(x)/x (the unnormalized sinc), with value 1 at 0.
_sinc_mysinc(x) = x == 0 ? one(float(x)) : sin(x) / x

"""
    sinc(F, pref=chebfunpref())

Port of @chebfun/sinc.m: `sin(F) ./ F` with the value 1 where `F = 0`.  Note
that this is the *unnormalized* sinc function sin(x)/x (Julia's `sinc(x)` for
numbers is sin(pi x)/(pi x)).
"""
Base.sinc(F::AbstractChebfun, pref = nothing) = compose(F, _sinc_mysinc, _arith_pref(pref))

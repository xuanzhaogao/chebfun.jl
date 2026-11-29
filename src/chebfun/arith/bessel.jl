# Port of @chebfun/besselj.m, bessely.m, besseli.m, besselk.m, besselh.m,
# airy.m.

"""
    besselj(nu, F, scale=0, pref=chebfunpref())

Port of @chebfun/besselj.m: Bessel function of the first kind of the chebfun
`F`.  To handle the singularity of `besselj` at 0 for non-integer `nu`, the
result is computed as `F.^nu .* compose(F, x -> besselj(nu, x)/x^nu)`.  If
`scale == 1`, the result is multiplied by `exp(-abs(imag(F)))`.  If `nu` is a
vector and `F` a scalar-valued chebfun, a quasimatrix with one column per
order is returned.
"""
function besselj(nu, F::AbstractChebfun, scale = 0, pref = nothing)
    pref = _arith_pref(pref)
    # Check the inputs:
    if any(v -> !isreal(v), nu)
        cheb_error("CHEBFUN:CHEBFUN:besselj:nu",
                   "The first argument of besselj must be a real-valued.")
    end
    numCols = numColumns(F)
    if length(nu) > 1 && numCols > 1
        cheb_error("CHEBFUN:CHEBFUN:besselj:size",
                   "At least one of NU and F must be a scalar.")
    end
    if length(nu) == 1
        return _besselj_columnBesselj(first(nu), F, scale, pref)
    else
        return Quasimatrix(ChebFun[_besselj_columnBesselj(nuk, F, scale, pref) for nuk in vec(collect(nu))])
    end
end

function _besselj_columnBesselj(nu, f, scale, pref)
    # Compute f.^nu (this handles the singularity at zero):
    fnu = power(f, nu)
    # Compute besselj(nu, f)./f.^nu:
    g = compose(f, x -> _besselj_h(nu, x), pref)
    # Combine the two:
    g = times(fnu, g)
    # Scale:
    if scale == 1
        scl = exp(uminus(abs(imag(f))))
        g = times(scl, g)
    end
    return g
end

# besselj(nu, x)./(x.^nu), with the limit 2^(-nu)/gamma(nu+1) at x = 0.
function _besselj_h(nu, x)
    if x == 0
        return 2.0^(-nu) / gamma(nu + 1)
    end
    return mbesselj(nu, x) / mpower(x, nu)
end

"""
    bessely(nu, F, scale=0, pref=chebfunpref())

Port of @chebfun/bessely.m: Bessel function of the second kind of the chebfun
`F`, which must have no roots in its domain.  If `scale == 1`, the result is
multiplied by `exp(-abs(imag(F)))`.
"""
function bessely(nu, F::AbstractChebfun, scale = 0, pref = nothing)
    pref = _arith_pref(pref)
    return _arith_map(f -> _bessely_columnBessely(nu, f, scale, pref), F)
end

function _bessely_columnBessely(nu, f, scale, pref)
    # Check for roots:
    r = roots(f, "nojump", "nozerofun")
    if length(r) > 0
        cheb_error("CHEBFUN:CHEBFUN:bessely:zero", "F has roots in its domain.")
    end
    # Compose:
    g = compose(f, x -> mbessely(nu, x), pref)
    # Scale:
    if scale == 1
        scl = exp(uminus(abs(imag(f))))
        g = times(scl, g)
    end
    return g
end

"""
    besselk(nu, F, scale=0, pref=chebfunpref())

Port of @chebfun/besselk.m: modified Bessel function of the second kind of
the chebfun `F`, which must have no roots in its domain.  If `scale == 1`,
the result is multiplied by `exp(F)`.
"""
function besselk(nu, F::AbstractChebfun, scale = 0, pref = nothing)
    pref = _arith_pref(pref)
    return _arith_map(f -> _besselk_columnBesselk(nu, f, scale, pref), F)
end

function _besselk_columnBesselk(nu, f, scale, pref)
    # Check for roots:
    r = roots(f, "nojump", "nozerofun")
    if length(r) > 0
        cheb_error("CHEBFUN:CHEBFUN:besselk:zero", "F has roots in its domain.")
    end
    # Compose:
    g = compose(f, x -> mbesselk(nu, x), pref)
    # Scale:
    if scale == 1
        scl = exp(f)
        g = times(scl, g)
    end
    return g
end

"""
    besseli(nu, F, scale=0, pref=chebfunpref())

Port of @chebfun/besseli.m: modified Bessel function of the first kind,
`im^(-nu) * besselj(nu, im*F)`.
"""
function besseli(nu, f::AbstractChebfun, args...)
    scl = complex(0.0, 1.0)^(-nu)
    return mtimes(scl, besselj(nu, mtimes(im, f), args...))
end

"""
    besselh(nu, k, F, scale=0, pref=chebfunpref())
    besselh(nu, F)                          (k = 1)

Port of @chebfun/besselh.m: Hankel function of the k-th kind (k = 1 or 2) of
the chebfun `F`, which must have no roots in its domain.  If `scale == 1`,
the result is multiplied by `exp(-im*F)` (k = 1) or `exp(im*F)` (k = 2).
"""
function besselh(nu, k::Integer, F::AbstractChebfun, scale = 0, pref = nothing)
    pref = _arith_pref(pref)
    return _arith_map(f -> _besselh_columnBesselh(nu, k, f, scale, pref), F)
end
# besselh(nu, F) and besselh(nu, F, scale) (MATLAB: K is a CHEBFUN):
besselh(nu, F::AbstractChebfun, scale = 0) = besselh(nu, 1, F, scale)

function _besselh_columnBesselh(nu, k, f, scale, pref)
    # Check for roots:
    r = roots(f, "nojump", "nozerofun")
    if length(r) > 0
        cheb_error("CHEBFUN:CHEBFUN:besselh:zero", "F has roots in its domain.")
    end
    # Compose:
    g = compose(f, x -> mbesselh(nu, k, x), pref)
    # Scale:
    if scale == 1
        sgn = (-1)^k              # -1 for k = 1, 1 for k = 2.
        scl = exp(mtimes(sgn * im, f))
        g = times(scl, g)
    end
    return g
end

"""
    airy(K, F, scale=0, pref=chebfunpref())
    airy(F)                                  (K = 0)

Port of @chebfun/airy.m: Airy functions of the chebfun `F`: K = 0: Ai,
K = 1: Ai', K = 2: Bi, K = 3: Bi'.  If `scale == 1`, Ai and Ai' are
multiplied by `exp(2/3*F.^(3/2))` and Bi, Bi' by
`exp(-abs(2/3*real(F.^(3/2))))`.  (`airy(K, F, pref)` is also accepted.)
"""
airy(F::AbstractChebfun) = airy(0, F, 0, chebfunpref())
function airy(K::Integer, F::AbstractChebfun, scale = 0, pref = nothing)
    if _arith_ispref(scale)
        pref = scale
        scale = 0
    end
    pref = _arith_pref(pref)
    return _arith_map(f -> _airy_columnAiry(K, f, scale, pref), F)
end

function _airy_columnAiry(K, f, scale, pref)
    # Compose:
    g = compose(f, x -> mairy(K, x), nothing, pref)
    # Scale:
    if scale == 0
        # Nothing to do.
    elseif scale == 1 && (K == 0 || K == 1)
        scl = exp(mtimes(2 / 3, power(f, 3 / 2)))
        g = times(scl, g)
    elseif scale == 1 && (K == 2 || K == 3)
        scl = exp(uminus(abs(mtimes(2 / 3, real(power(f, 3 / 2))))))
        g = times(scl, g)
    else
        cheb_error("CHEBFUN:CHEBFUN:airy:params", "Invalid parameter selection.")
    end
    return g
end

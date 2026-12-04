# Port of @chebfun/ellipj.m and ellipke.m.

# Values of m slightly outside [0, 1] (within tol) are set to 0.  (As in
# MATLAB's chebfun/ellipj.m, values slightly above 1 are also set to 0.)
function _ellip_fudge(x, tol)
    x = copy(float.(x))
    for i in eachindex(x)
        if x[i] < 0 && x[i] > -tol
            x[i] = 0.0
        end
    end
    for i in eachindex(x)
        if x[i] > 1 && x[i] < 1 + tol
            x[i] = 0.0
        end
    end
    return x
end
_ellip_fudge(x::Number, tol) = _ellip_fudge([x], tol)[1]

# MATLAB 1i*m for a scalar or chebfun m.
_ellip_im(m::Number) = im * m
_ellip_im(m) = mtimes(im, m)
_ellip_oneminus(m::Number) = 1 - m
_ellip_oneminus(m) = minus(1, m)

"""
    sn = ellipj(u, m, pref)
    sn, cn, dn = ellipj(u, m, pref; nargout=3)

Port of @chebfun/ellipj.m: Jacobi elliptic functions of the chebfun `u` with
parameter `m` (a scalar or a chebfun with values in [0, 1]); or of the
scalar `u` with a chebfun parameter `m`.  Complex `u` is handled with the
addition formulas.  The third argument may be a preference or a tolerance
(default `chebfuneps`) passed to the AGM iteration of MATLAB's `ellipj`
(`mellipj`).  The cost depends on `nargout`.
"""
function ellipj(u, m, pref = nothing; nargout::Int = 1)
    (u isa AbstractChebfun || m isa AbstractChebfun) ||
        cheb_error("CHEBFUN:CHEBFUN:ellipj:inputs", "U or M must be a CHEBFUN.")
    if pref === nothing
        pref = chebfunpref()
        tol = pref.techPrefs.chebfuneps
    elseif !(pref isa MStruct || pref isa ChebfunPref)
        tol = pref
        pref = chebfunpref()
    else
        pref = chebfunpref(pref)
        tol = pref.techPrefs.chebfuneps
    end

    if isreal(u)
        if _arith_isnum(m)          # U = CHEBFUN, M = double
            mm = m
            sn = compose(u, VecOp(U -> mellipj(U, mm, tol)[1]), pref)
            if nargout >= 2
                cn = compose(u, VecOp(U -> mellipj(U, mm, tol)[2]), pref)
            end
            if nargout == 3
                dn = compose(u, VecOp(U -> mellipj(U, mm, tol)[3]), pref)
            end
        elseif _arith_isnum(u)      # U = double, M = CHEBFUN
            mTol = max(maximum(eps() .* vscale(m)), tol)
            uu = u
            sn = compose(m, VecOp(M -> mellipj(uu, _ellip_fudge(M, mTol), tol)[1]), pref)
            if nargout >= 2
                cn = compose(m, VecOp(M -> mellipj(uu, _ellip_fudge(M, mTol), tol)[2]), pref)
            end
            if nargout == 3
                dn = compose(m, VecOp(M -> mellipj(uu, _ellip_fudge(M, mTol), tol)[3]), pref)
            end
        else                        # U = CHEBFUN, M = CHEBFUN
            mTol = max(maximum(eps() .* vscale(m)), tol)
            sn = compose(u, VecOp((U, M) -> mellipj(U, _ellip_fudge(M, mTol), tol)[1]), m, pref)
            if nargout >= 2
                cn = compose(u, VecOp((U, M) -> mellipj(U, _ellip_fudge(M, mTol), tol)[2]), m, pref)
            end
            if nargout == 3
                dn = compose(u, VecOp((U, M) -> mellipj(U, _ellip_fudge(M, mTol), tol)[3]), m, pref)
            end
        end
    else
        s, c, d = ellipj(real(u), m, tol; nargout = 3)          # real values
        s1, c1, d1 = ellipj(imag(u), _ellip_oneminus(m), tol; nargout = 3)   # imaginary values
        denom = rdivide(1, plus(power(c1, 2), times(m, power(times(s, s1), 2))))
        sn = times(plus(times(s, d1), times(times(times(mtimes(im, c), d), s1), c1)), denom)
        if nargout >= 2
            cn = times(minus(times(c, c1), times(times(times(mtimes(im, s), d), s1), d1)), denom)
        end
        if nargout == 3
            dn = times(minus(times(times(d, c1), d1), times(times(times(_ellip_im(m), s), c), s1)), denom)
        end
    end
    nargout == 1 && return sn
    nargout == 2 && return (sn, cn)
    return (sn, cn, dn)
end

"""
    k = ellipke(m, pref)
    k, e = ellipke(m, pref; nargout=2)

Port of @chebfun/ellipke.m: complete elliptic integrals of the first (`k`)
and second (`e`) kind of the chebfun `m` (values in [0, 1]).  The second
argument may be a preference or a tolerance.
"""
function ellipke(m::AbstractChebfun, pref = nothing; nargout::Int = 1)
    tol = eps()
    if pref === nothing
        pref = chebfunpref()
        tol = max(pref.techPrefs.chebfuneps, tol)
    elseif pref isa Number
        tol = max(pref, tol)
        pref = chebfunpref()
        pref.techPrefs.chebfuneps = tol
    else
        pref = chebfunpref(pref)
        tol = max(pref.techPrefs.chebfuneps, tol)
    end

    nm = _arith_numel(m)
    k = Vector{ChebFun}(undef, nm)
    for j in nm:-1:1
        mj = _arith_col(m, j)
        mTol = max(maximum(eps() .* vscale(mj)), tol)
        try
            k[j] = compose(mj, VecOp(M -> mellipke(_ellip_fudge(M, mTol), 0.1 * tol)[1]), pref)
        catch ME
            if ME isa ChebfunError && ME.identifier == "MATLAB:ellipke:MOutOfRange"
                cheb_error("CHEBFUN:CHEBFUN:ellipke:MOutOfRange",
                           "M must be in the range 0 <= M <= 1.")
            end
            rethrow()
        end
    end
    K = _arith_fromcols(k)
    nargout < 2 && return K

    e = Vector{ChebFun}(undef, nm)
    for j in nm:-1:1
        mj = _arith_col(m, j)
        mTol = max(maximum(eps() .* vscale(mj)), tol)
        e[j] = compose(mj, VecOp(M -> mellipke(_ellip_fudge(M, mTol), tol)[2]), pref)
    end
    return K, _arith_fromcols(e)
end

# MATLAB-semantics scalar special functions needed by the chebfun "arith"
# group (see DESIGN.md, section 1).  MATLAB returns NaN/Inf/complex values
# where Julia's SpecialFunctions throw DomainErrors; these helpers reproduce
# MATLAB's values.

"""MATLAB `gamma` for real arguments: `gamma(-n) = Inf` at the poles."""
mgamma(x::Real) = (x < 0 && isinteger(x)) ? Inf : gamma(float(x))
mgamma(x::Number) = gamma(x)

"""
MATLAB `erf`: for real arguments MATLAB's erf is bit-identical to openlibm's
(checked on 4001 points in [-pi, pi]; SpecialFunctions' differs in the last
bit for ~8% of them), so openlibm is used.  (MATLAB's erfc also equals
openlibm's, as does SpecialFunctions.erfc; MATLAB's gamma, erfinv, erfcinv
and erfcx match neither, so SpecialFunctions' are used for those.)
"""
merf(x::Float64) = ccall((:erf, Base.Math.libm), Float64, (Float64,), x)
merf(x::Real) = merf(Float64(x))
merf(x::Number) = erf(x)

"""
MATLAB `hypot`: for real arguments bit-identical to openlibm's hypot
(checked on 4001 random pairs; Julia's hypot differs in the last bit for
~13%).  (MATLAB's atan2 equals Julia's `atan(y, x)`.)
"""
mhypot(x::Float64, y::Float64) = ccall((:hypot, Base.Math.libm), Float64, (Float64, Float64), x, y)
mhypot(x::Real, y::Real) = mhypot(Float64(x), Float64(y))
mhypot(x::Number, y::Number) = hypot(x, y)

"""MATLAB `erfinv`: NaN outside [-1, 1]."""
merfinv(x::Real) = abs(x) > 1 ? NaN : erfinv(float(x))
"""MATLAB `erfcinv`: NaN outside [0, 2]."""
merfcinv(x::Real) = (x < 0 || x > 2) ? NaN : erfcinv(float(x))

# Bessel functions: MATLAB returns complex values for negative real x
# (non-integer order) and Inf at the singularity x = 0 for negative
# non-integer orders.
"""MATLAB `besselj(nu, x)`."""
function mbesselj(nu::Real, x::Real)
    if x < 0 && !isinteger(nu)
        return besselj(nu, complex(float(x)))
    elseif x == 0 && nu < 0 && !isinteger(nu)
        return Inf
    end
    return besselj(nu, float(x))
end
mbesselj(nu, x::Number) = besselj(nu, x)
"""MATLAB `bessely(nu, x)`."""
mbessely(nu::Real, x::Real) = x < 0 ? bessely(nu, complex(float(x))) : bessely(nu, float(x))
mbessely(nu, x::Number) = bessely(nu, x)
"""MATLAB `besseli(nu, x)`."""
function mbesseli(nu::Real, x::Real)
    if x < 0 && !isinteger(nu)
        return besseli(nu, complex(float(x)))
    elseif x == 0 && nu < 0 && !isinteger(nu)
        return Inf
    end
    return besseli(nu, float(x))
end
mbesseli(nu, x::Number) = besseli(nu, x)
"""MATLAB `besselk(nu, x)`."""
mbesselk(nu::Real, x::Real) = x < 0 ? besselk(nu, complex(float(x))) : besselk(nu, float(x))
mbesselk(nu, x::Number) = besselk(nu, x)
"""MATLAB `besselh(nu, k, x)`."""
mbesselh(nu::Real, k::Integer, x::Real) = x < 0 ? besselh(nu, k, complex(float(x))) : besselh(nu, k, float(x))
mbesselh(nu, k::Integer, x::Number) = besselh(nu, k, x)

"""
    mairy(K, x)

MATLAB `airy(K, x)`: K = 0: Ai(x), 1: Ai'(x), 2: Bi(x), 3: Bi'(x).
"""
function mairy(K::Integer, x::Number)
    K == 0 && return airyai(x)
    K == 1 && return airyaiprime(x)
    K == 2 && return airybi(x)
    K == 3 && return airybiprime(x)
    cheb_error("MATLAB:airy:BadK", "K must be an integer, 0, 1, 2 or 3.")
end
mairy(x::Number) = airyai(x)

"""MATLAB `reallog`: error for negative values."""
function mreallog(x::Real)
    x < 0 && cheb_error("MATLAB:reallog:complexResult", "Reallog produced complex result.")
    return log(float(x))
end

"""
    sn, cn, dn = mellipj(u, m, tol=eps())

Port of MATLAB's `ellipj` (Jacobi elliptic functions by the AGM / descending
Landen transformation).  `u` and `m` are arrays of the same size (or one of
them scalar); `0 <= m <= 1`.  The AGM iteration runs on all entries
simultaneously, exactly as in MATLAB.
"""
function mellipj(u, m, tol = eps())
    if !isreal(u) || !isreal(m) || !isreal(tol)
        cheb_error("MATLAB:ellipj:ComplexInputs", "Input arguments must be real.")
    end
    sz = u isa Number ? (m isa Number ? () : size(m)) : size(u)
    uu = u isa Number ? fill(float(u), sz == () ? 1 : prod(sz)) : vec(float.(u))
    mm = m isa Number ? fill(float(m), length(uu)) : vec(float.(m))
    if u isa Number && !(m isa Number)
        uu = fill(float(u), length(mm))
    end
    length(uu) == length(mm) || cheb_error("MATLAB:ellipj:InputSizeMismatch",
                                           "U and M must be the same size.")
    mmax = length(uu)
    if !all(v -> v >= 0, mm) || any(v -> v > 1, mm)
        cheb_error("MATLAB:ellipj:MOutOfRange", "M must be in the range 0 <= M <= 1.")
    end
    if !(tol isa Number) || tol < 0 || !isfinite(tol)
        cheb_error("MATLAB:ellipj:NegativeTolerance", "The tolerance must be a positive scalar.")
    end
    chunk = 10
    a = zeros(chunk, mmax)
    c = zeros(chunk, mmax)
    b = zeros(chunk, mmax)
    a[1, :] .= 1
    c[1, :] .= sqrt.(mm)
    b[1, :] .= sqrt.(1 .- mm)
    n = zeros(Int, mmax)
    i = 1
    while any(v -> abs(v) > tol, view(c, i, :))
        i += 1
        if i > size(a, 1)
            a = [a; zeros(chunk, mmax)]
            b = [b; zeros(chunk, mmax)]
            c = [c; zeros(chunk, mmax)]
        end
        a[i, :] .= 0.5 .* (a[i-1, :] .+ b[i-1, :])
        b[i, :] .= sqrt.(a[i-1, :] .* b[i-1, :])
        c[i, :] .= 0.5 .* (a[i-1, :] .- b[i-1, :])
        if c[i, :] == c[i-1, :]
            cheb_error("MATLAB:ellipj:FailedConvergence", "Failed to converge.")
        end
        for j in 1:mmax
            if abs(c[i, j]) <= tol && abs(c[i-1, j]) > tol
                n[j] = i - 1
            end
        end
    end
    phin = zeros(i, mmax)
    phin[i, :] .= (2.0 .^ n) .* a[i, :] .* uu
    while i > 1
        i -= 1
        phin[i, :] .= phin[i+1, :]
        for j in 1:mmax
            if n[j] >= i
                phin[i, j] = 0.5 * (asin(c[i+1, j] * sin(rem(phin[i+1, j], 2pi)) / a[i+1, j]) +
                                    phin[i+1, j])
            end
        end
    end
    sn = sin.(rem.(phin[1, :], 2pi))
    cn = cos.(rem.(phin[1, :], 2pi))
    dn = sqrt.(1 .- mm .* sn .^ 2)
    for j in 1:mmax
        if mm[j] == 1
            sn[j] = tanh(uu[j])
            cn[j] = sech(uu[j])
            dn[j] = sech(uu[j])
        end
        if mm[j] == 0
            dn[j] = 1.0
        end
    end
    if sz == ()
        return sn[1], cn[1], dn[1]
    end
    return reshape(sn, sz), reshape(cn, sz), reshape(dn, sz)
end

"""
    k, e = mellipke(m, tol=eps())

Port of MATLAB's `ellipke` (complete elliptic integrals of the first and
second kind by the AGM).  The iteration runs on all entries of `m`
simultaneously, exactly as in MATLAB.
"""
function mellipke(m, tol = eps())
    if !isreal(m) || !isreal(tol)
        cheb_error("MATLAB:ellipke:ComplexInputs", "Input arguments must be real.")
    end
    isscal = m isa Number
    mv = isscal ? [float(m)] : float.(collect(m))
    if isempty(mv)
        return zeros(size(mv)), zeros(size(mv))
    end
    if any(v -> v < 0, mv) || any(v -> v > 1, mv)
        cheb_error("MATLAB:ellipke:MOutOfRange", "M must be in the range 0 <= M <= 1.")
    end
    if !(tol isa Number) || tol < 0 || !isfinite(tol)
        cheb_error("MATLAB:ellipke:NegativeTolerance", "The tolerance must be a positive scalar.")
    end
    a0 = ones(size(mv))
    b0 = sqrt.(1 .- mv)
    c0 = fill(NaN, size(mv))
    s0 = copy(mv)
    i1 = 0
    mm = Inf
    a1 = a0
    while mm > tol
        a1 = (a0 .+ b0) ./ 2
        b1 = sqrt.(a0 .* b0)
        c1 = (a0 .- b0) ./ 2
        i1 += 1
        w1 = 2.0^i1 .* c1 .^ 2
        mm = maximum(w1)
        if isequal(c0, c1)
            cheb_error("MATLAB:ellipke:FailedConvergence", "Failed to converge.")
        end
        s0 = s0 .+ w1
        a0 = a1
        b0 = b1
        c0 = c1
    end
    k = pi ./ (2 .* a1)
    e = k .* (1 .- s0 ./ 2)
    for j in eachindex(mv)
        if mv[j] == 1
            e[j] = 1.0
            k[j] = Inf
        end
    end
    return isscal ? (k[1], e[1]) : (k, e)
end


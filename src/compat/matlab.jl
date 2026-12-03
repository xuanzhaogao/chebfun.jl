# Helpers reproducing MATLAB semantics that differ from Julia's defaults.
#
# READ DESIGN.md ("MATLAB -> Julia pitfalls") before porting code.  The most
# important differences handled here:
#   * round(x) in MATLAB rounds ties AWAY from zero; Julia rounds ties to even.
#       -> use mround(x)  (or mround(Int, x) for indices).
#   * norm(A) of a MATRIX in MATLAB is the 2-norm (largest singular value) and
#     norm(A, inf) is the max row sum; Julia's norm(A) is Frobenius.
#       -> use mnorm(A, p).
#   * max/min in MATLAB ignore NaNs; Julia propagates them.
#       -> use mmax/mmin (elementwise) and mmaximum/mminimum (reductions).
#   * sort of complex numbers in MATLAB orders by abs, then angle.
#       -> use msort / msortperm.
#   * unique in MATLAB returns sorted values.  -> use munique.
#   * sqrt/log/acos/asin/... of out-of-domain reals return complex in MATLAB.
#       -> use msqrt, mlog, macos, masin, mpower, ...
#   * sum/prod/max/min/mean/any/all of a MATRIX in MATLAB work column-wise.
#       -> always pass dims=1 in Julia for matrices.

using LinearAlgebra

# ------------------------------------------------------------------ rounding --
"""MATLAB `round`: ties away from zero."""
mround(x::Real) = round(x, RoundNearestTiesAway)
mround(x::Complex) = complex(mround(real(x)), mround(imag(x)))
mround(::Type{T}, x::Real) where {T<:Integer} = round(T, x, RoundNearestTiesAway)
mround(x::AbstractArray) = mround.(x)
"""MATLAB `round(x, n)` (n digits)."""
mround(x::Real, n::Integer) = round(x, RoundNearestTiesAway; digits = n)
mround(x::Complex, n::Integer) = complex(mround(real(x), n), mround(imag(x), n))

"""MATLAB `fix`: round toward zero."""
fix(x::Real) = trunc(x)
fix(x::Complex) = complex(trunc(real(x)), trunc(imag(x)))
fix(x::AbstractArray) = fix.(x)

"""MATLAB scalar `rem`, with round-off compensation for fractional divisors."""
function mrem(x::Real, y::Real)
    x, y = promote(float(x), float(y))
    if isfinite(x) && isfinite(y) && !isinteger(y)
        q = x / y
        # A nonzero quotient within rounding distance of an integer
        # represents an exact multiple. Preserve the sign of the dividend.
        if isinf(q) || (!iszero(q) && abs(q - round(q)) <= eps(typeof(q)) * abs(q))
            return copysign(zero(x), x)
        end
    end
    return rem(x, y)
end

"""MATLAB scalar `mod`, whose result has the sign of the divisor."""
function mmod(x::Real, y::Real)
    iszero(y) && return x
    r = mrem(x, y)
    iszero(r) && return copysign(r, y)
    return !isnan(r) && signbit(r) != signbit(y) ? r + y : r
end

# --------------------------------------------------------------------- norms --
"""
    mnorm(A, p=2)

MATLAB `norm`.  For vectors identical to `LinearAlgebra.norm`; for matrices:
p=2 -> largest singular value, p=1 -> max column sum, p=Inf -> max row sum,
p="fro" / :fro -> Frobenius.
"""
function mnorm(A::AbstractMatrix, p = 2)
    if size(A, 1) == 1 || size(A, 2) == 1
        return mnorm(vec(A), p)
    end
    if p isa AbstractString || p isa Symbol
        String(p) == "fro" && return norm(A)
        String(p) == "inf" && return opnorm(A, Inf)
        error("mnorm: unknown norm type $p")
    end
    isempty(A) && return 0.0
    return opnorm(A, p)
end
function mnorm(x::AbstractVector, p = 2)
    if p isa AbstractString || p isa Symbol
        String(p) == "fro" && return norm(x)
        String(p) == "inf" && return norm(x, Inf)
        String(p) == "-inf" && return norm(x, -Inf)
        error("mnorm: unknown norm type $p")
    end
    isempty(x) && return 0.0
    return norm(x, p)
end
mnorm(x::Number, p = 2) = abs(x)

# ------------------------------------------------------------ NaN-aware max --
"""MATLAB `max(a, b)` (elementwise, NaN ignored unless both NaN)."""
mmax(a::Real, b::Real) = isnan(a) ? b : (isnan(b) ? a : max(a, b))
mmin(a::Real, b::Real) = isnan(a) ? b : (isnan(b) ? a : min(a, b))
mmax(a, b) = mmax.(a, b)
mmin(a, b) = mmin.(a, b)

"""
    mmaximum(x; dims)

MATLAB `max(x, [], dims)` ignoring NaNs (NaN only if all entries are NaN).
For complex input MATLAB compares abs values (ties broken by angle); this is
handled as well.  Without `dims`, a vector is reduced to a scalar and a matrix
is reduced column-wise (MATLAB default) -- returns a 1xm Matrix.
"""
function mmaximum(x::AbstractVector{<:Real})
    isempty(x) && return eltype(x)[]
    m = NaN
    for v in x
        if !isnan(v) && (isnan(m) || v > m)
            m = v
        end
    end
    return isnan(m) ? oftype(float(first(x)), NaN) : m
end
function mminimum(x::AbstractVector{<:Real})
    isempty(x) && return eltype(x)[]
    m = NaN
    for v in x
        if !isnan(v) && (isnan(m) || v < m)
            m = v
        end
    end
    return isnan(m) ? oftype(float(first(x)), NaN) : m
end
mmaximum(x::AbstractVector{<:Complex}) = x[mfindmax(x)[2]]
mminimum(x::AbstractVector{<:Complex}) = x[mfindmin(x)[2]]
function mmaximum(x::AbstractMatrix; dims = 1)
    if dims == 1
        return reshape([mmaximum(view(x, :, j)) for j in axes(x, 2)], 1, :)
    else
        return reshape([mmaximum(view(x, i, :)) for i in axes(x, 1)], :, 1)
    end
end
function mminimum(x::AbstractMatrix; dims = 1)
    if dims == 1
        return reshape([mminimum(view(x, :, j)) for j in axes(x, 2)], 1, :)
    else
        return reshape([mminimum(view(x, i, :)) for i in axes(x, 1)], :, 1)
    end
end

"""
    mfindmax(x) -> (value, index)

MATLAB `[y, i] = max(x)` for a vector: NaNs ignored, first occurrence; for
complex input compares `abs` then `angle`.
"""
function mfindmax(x::AbstractVector)
    best = 0
    for i in eachindex(x)
        v = x[i]
        _isnanany(v) && continue
        if best == 0 || _mgt(v, x[best])
            best = i
        end
    end
    best == 0 && return (isempty(x) ? (eltype(x)[], 0) : (x[1], 1))
    return (x[best], best)
end
function mfindmin(x::AbstractVector)
    best = 0
    for i in eachindex(x)
        v = x[i]
        _isnanany(v) && continue
        if best == 0 || _mgt(x[best], v)
            best = i
        end
    end
    best == 0 && return (isempty(x) ? (eltype(x)[], 0) : (x[1], 1))
    return (x[best], best)
end
_isnanany(v::Number) = isnan(v)
_mgt(a::Real, b::Real) = a > b
_mgt(a::Number, b::Number) = (abs(a) > abs(b)) || (abs(a) == abs(b) && angle(a) > angle(b))

# ------------------------------------------------------------------- sorting --
"""MATLAB `sort`: complex values are ordered by abs, then by angle."""
msort(x::AbstractVector{<:Real}; rev::Bool = false) = sort(x; rev = rev)
msort(x::AbstractVector; rev::Bool = false) = x[msortperm(x; rev = rev)]
msortperm(x::AbstractVector{<:Real}; rev::Bool = false) = sortperm(x; rev = rev, alg = MergeSort)
function msortperm(x::AbstractVector; rev::Bool = false)
    if all(isreal, x)
        return sortperm(real.(x); rev = rev, alg = MergeSort)
    end
    return sortperm(collect(zip(abs.(x), angle.(x))); rev = rev, alg = MergeSort)
end

"""MATLAB `unique`: sorted unique values (-0.0 == 0.0; NaNs kept distinct)."""
function munique(x::AbstractVector)
    s = msort(collect(x))
    out = similar(s, 0)
    for v in s
        if isempty(out) || !(v == out[end])
            push!(out, v + zero(v))   # (+0 turns -0.0 into 0.0)
        end
    end
    return out
end
munique(x::AbstractMatrix) = munique(vec(x))

# ------------------------------------------------------- complex-on-demand ----
# MATLAB evaluates these elementwise: in-domain real entries get the real
# result (exactly the real function's value), out-of-domain entries the
# complex one, on MATLAB's side of the branch cut:
#   acos(2) = +1.317i, acos(-2) = pi - 1.317i, asin(2) = pi/2 - 1.317i,
#   atanh(-2) = -0.549 - pi/2 i  (checked against MATLAB R2025a).
# log2/log10 of a negative real: real part log2(|x|), imaginary pi/log(2).
# MATLAB's real exp, log, log1p, expm1, sinh, cosh, tanh, asinh, acosh,
# atanh, asin, acos, atan and tan are bit-identical to openlibm (fdlibm),
# Julia's native versions are not (checked against MATLAB R2025a on 4001
# points each).  MATLAB's sin, cos, log2 and log10 match neither (no exact
# equivalent available; Julia's are used).
for f in (:exp, :log, :log1p, :expm1, :sinh, :cosh, :tanh, :asinh, :acosh,
          :atanh, :asin, :acos, :atan, :tan)
    olf = Symbol(:_ol_, f)
    @eval $olf(x::Float64) = ccall(($(QuoteNode(f)), Base.Math.libm), Float64, (Float64,), x)
    @eval $olf(x::Real) = $f(x)
end

_mbr_acos(v) = acos(complex(v, v > 1 ? -0.0 : 0.0))
_mbr_asin(v) = asin(complex(v, v > 1 ? -0.0 : 0.0))
_mbr_atanh(v) = atanh(complex(v, v < -1 ? -0.0 : 0.0))
_mbr_log2(v) = complex(log2(-v), pi / log(2))
_mbr_log10(v) = complex(log10(-v), pi / log(10))
# (MATLAB name, complex-argument function, real in-domain evaluator,
#  out-of-domain complex evaluator, in-domain test)
for (mf, f, rf, cf, indom) in (
        (:msqrt, :sqrt, :sqrt, :(v -> sqrt(complex(v))), :(v -> !(v < 0))),
        (:mlog, :log, :_ol_log, :(v -> log(complex(v))), :(v -> !(v < 0))),
        (:mlog2, :log2, :log2, :_mbr_log2, :(v -> !(v < 0))),
        (:mlog10, :log10, :log10, :_mbr_log10, :(v -> !(v < 0))),
        (:mlog1p, :log1p, :_ol_log1p, :(v -> log1p(complex(v))), :(v -> !(v < -1))),
        (:masin, :asin, :_ol_asin, :_mbr_asin, :(v -> !(v < -1 || v > 1))),
        (:macos, :acos, :_ol_acos, :_mbr_acos, :(v -> !(v < -1 || v > 1))),
        (:matanh, :atanh, :_ol_atanh, :_mbr_atanh, :(v -> !(v < -1 || v > 1))),
        (:macosh, :acosh, :_ol_acosh, :(v -> acosh(complex(v))), :(v -> !(v < 1))))
    @eval begin
        function $mf(x::Real)
            v = float(x)
            return $indom(v) ? $rf(v) : $cf(v)
        end
        $mf(x::Complex) = $f(x)
        function $mf(x::AbstractArray{<:Real})
            xf = float.(x)
            all($indom, xf) && return $rf.(xf)
            return map(v -> $indom(v) ? complex($rf(v)) : $cf(v), xf)
        end
        $mf(x::AbstractArray) = $f.(x)
    end
end
# Functions real on the whole real line: MATLAB-exact real evaluation.
for (mf, f) in ((:mexp, :exp), (:mexpm1, :expm1), (:msinh, :sinh), (:mcosh, :cosh),
                (:mtanh, :tanh), (:masinh, :asinh), (:matan, :atan), (:mtan, :tan))
    olf = Symbol(:_ol_, f)
    @eval begin
        $mf(x::Real) = $olf(float(x))
        $mf(x::Complex) = $f(x)
        $mf(x::AbstractArray{<:Real}) = map(v -> $olf(float(v)), x)
        $mf(x::AbstractArray) = $f.(x)
    end
end
masec(x) = macos(1 ./ x)
macsc(x) = masin(1 ./ x)
masech(x) = macosh(1 ./ x)
macoth(x) = matanh(1 ./ x)

_libmpow(x::Float64, y::Float64) = ccall((:pow, Base.Math.libm), Float64, (Float64, Float64), x, y)

_mpower_real(x, p) = isnan(x) || isnan(p) ? NaN : _libmpow(x, p)
_mpower_narrow(z) = iszero(imag(z)) ? real(z) : z

"""
    mpower(x, p)

MATLAB `x.^p` (elementwise), including implicit expansion and real storage
when every imaginary part is zero. Finite fractional powers of a negative
real base use the upper side of the branch cut. Real powers use openlibm
`pow`, preserving MATLAB rounding and the sign of zero for odd powers.
"""
function mpower(x::Real, p::Real)
    a, b = Float64(x), Float64(p)
    if a < 0 && isfinite(b) && !isinteger(b)
        if isinteger(2b)
            magnitude = _libmpow(-a, b)
        elseif abs(b) > 1 && isfinite(a)
            b < 0 && return _mpower_narrow(inv(mpower(a, -b)))
            whole = trunc(b)
            magnitude = _libmpow(-a, whole) * mexp((b - whole) * mlog(-a))
        else
            magnitude = mexp(b * mlog(-a))
        end
        isinf(a) && iszero(magnitude) && return 0.0
        if b < 0 && (isinf(magnitude) || magnitude <= inv(floatmax(Float64)))
            # A negative fractional power can saturate in either the
            # positive power or its reciprocal.
            return _mpower_narrow(inv(mpower(a, -b)))
        end
        s, c = sincospi(b)
        if iszero(c)
            # Positive half-integer powers use the sign from odd powers of √a.
            re = b > 0 && s < 0 && isfinite(magnitude) ? -0.0 : 0.0
            return _mpower_narrow(complex(re, magnitude * s))
        end
        return _mpower_narrow(complex(magnitude * c, magnitude * s))
    end
    return _mpower_real(a, b)
end

# In the two products forming a complex component, treat infinities as
# signed limits. Zero factors vanish and the higher degree in Inf dominates.
function _mpower_sum_products(a, b, c, d)
    ab = (isinf(a) ? copysign(1.0, a) : a) * (isinf(b) ? copysign(1.0, b) : b)
    cd = (isinf(c) ? copysign(1.0, c) : c) * (isinf(d) ? copysign(1.0, d) : d)
    nab = iszero(ab) ? 0 : Int(isinf(a)) + Int(isinf(b))
    ncd = iszero(cd) ? 0 : Int(isinf(c)) + Int(isinf(d))
    coefficient = nab == ncd ? ab + cd : nab > ncd ? ab : cd
    return max(nab, ncd) == 0 || iszero(coefficient) ? coefficient : copysign(Inf, coefficient)
end

function _mpower_multiply(z, w)
    a, b = reim(z)
    c, d = reim(w)
    if isfinite(z) && isfinite(w)
        product = z * w
        !isnan(product) && return product
        # Scale the finite factors before subtracting two overflowing terms.
        _, ez = frexp(max(abs(a), abs(b)))
        _, ew = frexp(max(abs(c), abs(d)))
        scaled = complex(ldexp(a, -ez), ldexp(b, -ez)) *
                 complex(ldexp(c, -ew), ldexp(d, -ew))
        return complex(ldexp(real(scaled), ez + ew), ldexp(imag(scaled), ez + ew))
    end
    return complex(_mpower_sum_products(a, c, -b, d), _mpower_sum_products(a, d, b, c))
end

function _mpower_integer(z, n)
    # Visit the set bits from least significant to most significant.
    # Halving a double also handles integral exponents beyond typemax(Int).
    w = one(z)
    while n >= 1
        half = trunc(n / 2)
        n != 2half && (w = _mpower_multiply(w, z))
        n = half
        if n >= 1
            z = iszero(z) ? zero(z) : _mpower_multiply(z, z)
            iszero(imag(z)) && real(z) > 0 && (z = complex(real(z)))
        end
    end
    return w
end

function _mpower_polar(magnitude, phase)
    (!isfinite(phase) || isnan(magnitude)) && return complex(NaN, NaN)
    s, c = sincos(phase)
    re = iszero(c) ? c : magnitude * c
    im = iszero(s) ? s : magnitude * s
    return _mpower_narrow(complex(re, im))
end

function _mpower_exp(logamp, phase)
    logamp == -Inf && return 0.0
    (!isfinite(phase) || isnan(logamp)) && return complex(NaN, NaN)
    magnitude = mexp(logamp)
    if isinf(magnitude) && isfinite(logamp)
        s, c = sincos(phase)
        # Apply the phase before multiplying the factors of exp(logamp).
        scale = mexp(logamp / 2)
        if isfinite(scale)
            return _mpower_narrow(complex((c * scale) * scale, (s * scale) * scale))
        end
        # Even the smallest subnormal component overflows above this cap.
        scale = mexp(min(logamp, 1500.0) / 3)
        return _mpower_narrow(complex(((c * scale) * scale) * scale,
                                      ((s * scale) * scale) * scale))
    end
    return _mpower_polar(magnitude, phase)
end

function _mpower_logabs(z)
    radius = abs(z)
    if isfinite(z) && !isreal(z)
        small, large = minmax(abs(real(z)), abs(imag(z)))
        if isinf(radius)
            return mlog(large) + mlog1p((small / large)^2) / 2
        elseif 0.75 < radius < 1.25
            return mlog1p((large - 1) * (large + 1) + small^2) / 2
        end
    end
    return mlog(radius)
end

function _mpower_angle(z)
    x, y = reim(z)
    iszero(y) && return x < 0 ? Float64(pi) : 0.0
    (!isfinite(z) || iszero(x)) && return atan(y, x)
    theta = matan(abs(y / x))
    # Use the low part of π in the second and third quadrants, where
    # subtracting from the rounded π can put the phase on the wrong side.
    x < 0 && (theta = Float64(pi) - (theta - 1.2246467991473532e-16))
    return copysign(theta, y)
end

function _mpower_complex_real(z, p)
    x, y = reim(z)
    if isnan(z)
        return complex(iszero(x) && abs(p) == 1 ? 0.0 : NaN, NaN)
    end
    iszero(p) && return 1.0
    theta = _mpower_angle(z)
    if !isfinite(p)
        iszero(theta) && return _mpower_real(abs(z), p)
        isinf(p) && p * _mpower_logabs(z) < 0 && return 0.0
        return complex(NaN, NaN)
    end

    # Split the exponent so integer factors and square roots retain their
    # axial components even when a product overflows.
    whole = trunc(abs(p))
    fraction = abs(p) - whole
    w = _mpower_integer(z, whole)
    if !iszero(fraction)
        root = fraction == 0.5 ? sqrt(z) :
               _mpower_polar(mexp(fraction * _mpower_logabs(z)), fraction * theta)
        w = iszero(whole) ? root : _mpower_multiply(w, complex(root))
    end
    !isfinite(w) && (w = complex(real(w) + 0.0, imag(w)))
    p > 0 && return _mpower_narrow(w)
    # Here z has a nonzero imaginary part. A zero w came from underflow,
    # and the sign of its real component determines the sign of the pole.
    iszero(w) && return inv(real(w))
    x, y = reim(w)
    if isfinite(w)
        iszero(x) && return complex(0.0, -inv(y))
        small, large = minmax(abs(x), abs(y))
        # In the unequal-component division, the denominator can overflow.
        if small != large && isinf(large + small * (small / large))
            return copysign(0.0, x)
        end
    end
    return _mpower_narrow(inv(w))
end

function mpower(x::Complex, p::Complex)
    z, w = ComplexF64(x), ComplexF64(p)
    a, b = reim(w)
    if iszero(b)
        return iszero(imag(z)) ? mpower(real(z), a) : _mpower_complex_real(z, a)
    end
    (isnan(z) || isnan(w)) && return complex(NaN, NaN)
    logmag = _mpower_logabs(z)
    theta = _mpower_angle(z)
    if isfinite(z) && !iszero(z) && isfinite(w)
        logpower = w * complex(logmag, theta)
        if !isfinite(logpower)
            # A difference of overflowing products can still be finite.
            scale = max(abs(a), abs(b))
            scaled = complex(a / scale, b / scale) * complex(logmag, theta)
            logamp, phase = reim(logpower)
            !isfinite(logamp) && (logamp = scale * real(scaled))
            !isfinite(phase) && (phase = scale * imag(scaled))
            return _mpower_exp(logamp, phase)
        end
        return _mpower_exp(reim(logpower)...)
    end

    # Principal power exp(w*log(z)). Evaluate the log magnitude and phase
    # separately so a vanishing amplitude and exact axial phases survive.
    radial = iszero(a) ? 0.0 : a * logmag
    angular = -b * theta
    if isinf(a) && isinf(b)
        isone(z) && a == -b && return NaN
        # Remove the common infinite factor to resolve the amplitude
        # and exact cancellations in the phase.
        sa, sb = copysign(1.0, a), copysign(1.0, b)
        logamp = sa * logmag - sb * theta
        logamp < 0 && return 0.0
        logamp > 0 && iszero(sa * theta + sb * logmag) && return Inf
        return complex(NaN, NaN)
    end
    isinf(b) && iszero(theta) && logmag == Inf && a < 0 && return 0.0
    isinf(b) && isfinite(logmag) && angular == -Inf && return 0.0
    if isinf(logmag) && iszero(a) && angular != -Inf
        return complex(NaN, NaN)
    end
    logamp = radial + angular
    if isnan(logamp) && !(isinf(logmag) && isinf(b)) &&
       (!iszero(theta) || isfinite(logmag) && !iszero(logmag))
        # Separate true infinities from products of finite factors that
        # overflowed. Scale finite exponents before resolving cancellation.
        scale = isfinite(w) ? max(abs(a), abs(b)) : 1.0
        logamp = scale * _mpower_sum_products(a / scale, logmag, -b / scale, theta)
    end
    from_angle = iszero(theta) ? 0.0 : a * theta
    from_magnitude = iszero(logmag) ? 0.0 : b * logmag
    phase = from_angle + from_magnitude
    if isnan(phase) && isinf(logmag) && isfinite(b) && iszero(b / abs(a))
        # The opposing infinite phases cancel when the imaginary exponent
        # vanishes after scaling by the real exponent.
        phase = 0.0
    end
    return _mpower_exp(logamp, phase)
end

mpower(x::Real, p::Complex) = mpower(complex(x), p)
mpower(x::Complex, p::Real) = mpower(x, complex(p))
mpower(x::Number, p::Number) = x^p

function _mpower_array(x, p)
    values = broadcast(mpower, x, p)
    isempty(values) && return similar(values, Float64)
    if !isconcretetype(eltype(values))
        # Broadcast may widen mixed real and complex outputs to Number.
        T = mapreduce(typeof, promote_type, values)
        return map(value -> convert(T, value), values)
    end
    return values
end

function mpower(x::AbstractArray{<:Real}, p::Real)
    b = Float64(p)
    if isfinite(b) && !isinteger(b) && any(<(0), x)
        return _mpower_array(x, b)
    end
    return map(a -> _mpower_real(Float64(a), b), x)
end
mpower(x::AbstractArray, p::Number) = _mpower_array(x, p)
mpower(x::AbstractArray, p::AbstractArray) = _mpower_array(x, p)
mpower(x::Number, p::AbstractArray) = _mpower_array(x, p)

# -------------------------------------------------------- arrays & shapes ----
numel(x::AbstractArray) = length(x)
numel(x::Number) = 1
numel(::Nothing) = 0

"""MATLAB `linspace(a, b, n)` (same rounding as MATLAB)."""
function linspace(a::Number, b::Number, n::Integer = 100)
    n = max(n, 1)
    n == 1 && return [float(b)]
    n1 = n - 1
    if a == -b && n > 2
        # MATLAB's symmetric branch: y = (-n1:2:n1).*(b/n1), exact 0 in the middle.
        y = [k * (b / n1) for k in (-n1):2:n1]
        y[1] = a
        y[end] = b
        iseven(n1) && (y[div(n1, 2)+1] = zero(eltype(y)))
        return y
    end
    y = [a + k * (b - a) / n1 for k in 0:n1]
    y[1] = a
    y[end] = b
    return y
end

"""MATLAB `nextpow2`."""
function nextpow2(x::Real)
    x = abs(x)
    (x == 0 || !isfinite(x)) && return x == 0 ? 0 : x
    f, p = frexp(float(x))
    return f == 0.5 ? p - 1 : p
end

repmat(A::AbstractArray, m::Integer, n::Integer = m) = repeat(A, m, n)
repmat(a::Number, m::Integer, n::Integer = m) = fill(a, m, n)

fliplr(A::AbstractMatrix) = reverse(A, dims = 2)
fliplr(a::AbstractVector) = a           # (a column vector is unchanged)
flipud(A::AbstractMatrix) = reverse(A, dims = 1)
flipud(a::AbstractVector) = reverse(a)

eye(n::Integer) = Matrix{Float64}(I, n, n)
eye(m::Integer, n::Integer) = Matrix{Float64}(I, m, n)

"""Column vector (MATLAB `x(:)`)."""
colvec(x::AbstractArray) = vec(x)
colvec(x::Number) = [x]

"""Return `x` as a 1xn Matrix (MATLAB row vector)."""
rowmat(x::AbstractVector) = reshape(x, 1, :)
rowmat(x::AbstractMatrix) = reshape(x, 1, :)
rowmat(x::Number) = fill(x, 1, 1)

"""Return `x` as an nx1 Matrix (MATLAB column vector stored as a matrix)."""
colmat(x::AbstractVector) = reshape(x, :, 1)
colmat(x::AbstractMatrix) = size(x, 2) == 1 ? x : reshape(x, :, 1)
colmat(x::Number) = fill(x, 1, 1)

"""
    floatmat(x)

Convert a number / vector / matrix to a `Matrix{Float64}` or
`Matrix{ComplexF64}` (vectors become columns).  Complex data whose imaginary
parts are all exactly zero is narrowed to real (as MATLAB does after
arithmetic).
"""
floatmat(x::Number) = narrowreal(fill(_tofloat(x), 1, 1))
floatmat(x::AbstractVector) = narrowreal(reshape(_tofloatarr(x), :, 1))
floatmat(x::AbstractMatrix) = narrowreal(_tofloatarr(x))
floatmat(::Nothing) = zeros(0, 0)
_tofloat(x::Real) = Float64(x)
_tofloat(x::Complex) = ComplexF64(x)
_tofloatarr(x::AbstractArray{<:Real}) = Array{Float64}(x)
_tofloatarr(x::AbstractArray{<:Complex}) = Array{ComplexF64}(x)
function _tofloatarr(x::AbstractArray)
    isempty(x) && return Array{Float64}(undef, size(x))
    any(v -> v isa Complex, x) ? Array{ComplexF64}(x) : Array{Float64}(x)
end

"""Narrow complex arrays with all-zero imaginary parts to real (MATLAB-like)."""
narrowreal(x::AbstractArray{<:Real}) = x
function narrowreal(x::AbstractArray{<:Complex})
    all(v -> imag(v) == 0, x) ? real.(x) : x
end
narrowreal(x::Real) = x
narrowreal(x::Complex) = imag(x) == 0 ? real(x) : x

"""Float vector (MATLAB column vector)."""
floatvec(x::Number) = [_tofloat(x)]
floatvec(x::AbstractArray) = vec(_tofloatarr(x))

"""
    toeplitz(c, r=c)

MATLAB `toeplitz` (dense).  As in MATLAB, `c[1]` wins on the diagonal; with a
single complex argument the row is `conj(c)` (Hermitian Toeplitz).
"""
function toeplitz(c::AbstractVector, r::AbstractVector)
    m, n = length(c), length(r)
    T = promote_type(eltype(c), eltype(r))
    A = Matrix{T}(undef, m, n)
    for j in 1:n, i in 1:m
        A[i, j] = i >= j ? c[i-j+1] : r[j-i+1]
    end
    return A
end
function toeplitz(c::AbstractVector)
    r = conj.(c)
    A = toeplitz(c, r)
    return A
end

"""MATLAB `hankel(c, r)`."""
function hankel(c::AbstractVector, r::AbstractVector = zeros(eltype(c), length(c)))
    m, n = length(c), length(r)
    T = promote_type(eltype(c), eltype(r))
    A = zeros(T, m, n)
    for j in 1:n, i in 1:m
        k = i + j - 1
        A[i, j] = k <= m ? c[k] : r[k-m+1]
    end
    return A
end

"""MATLAB `polyval(p, x)` (p in descending powers)."""
function polyval(p::AbstractVector, x)
    y = zero(x) .+ (isempty(p) ? 0 : zero(eltype(p)))
    isempty(p) && return y
    y = fill!(similar(float.(x .+ zero(eltype(p)))), p[1])
    for k in 2:length(p)
        y = y .* x .+ p[k]
    end
    return y
end
function polyval(p::AbstractVector, x::Number)
    isempty(p) && return zero(x)
    y = p[1] + zero(x)
    for k in 2:length(p)
        y = y * x + p[k]
    end
    return y
end

"""MATLAB `polyfit(x, y, n)` (returns coefficients in descending powers)."""
function polyfit(x::AbstractVector{<:Number}, y::AbstractVector{<:Number}, n::Integer)
    V = [xi^(n - j) for xi in x, j in 0:n]
    Q, R = qr(V)
    p = R \ (Matrix(Q)' * y)
    return vec(p)
end

"""MATLAB `trapz(x, y)` for vectors."""
function trapz(x::AbstractVector, y::AbstractVector)
    s = zero(promote_type(eltype(x), eltype(y)))
    for k in 1:length(x)-1
        s += (x[k+1] - x[k]) * (y[k+1] + y[k]) / 2
    end
    return s
end

"""MATLAB `cumtrapz`"""
function cumtrapz(x::AbstractVector, y::AbstractVector)
    out = zeros(promote_type(eltype(x), eltype(y), Float64), length(y))
    for k in 2:length(x)
        out[k] = out[k-1] + (x[k] - x[k-1]) * (y[k] + y[k-1]) / 2
    end
    return out
end

"""MATLAB `isequal` for numeric arrays (shape-insensitive for vectors)."""
misequal(a, b) = size(a) == size(b) && all(a .== b)

"""MATLAB `chebfun.ismember`-like helper: indicator of `a` entries found in `b`."""
ismember(a::AbstractArray, b) = [x in b for x in a]
ismember(a::Number, b) = a in b

"""MATLAB `deal`-free helper for `[~, idx] = sort(x)`."""
sortidx(x::AbstractVector; rev = false) = msortperm(x; rev = rev)

"""MATLAB `mat2str`-like for messages."""
mat2str(x) = string(x)

"""MATLAB `num2str` for messages."""
num2str(x::Integer) = string(x)
num2str(x::Real) = isinteger(x) ? string(Int(x)) : string(round(x, sigdigits = 5))
num2str(x) = string(x)

# mfft / mifft: see src/compat/fft.jl

"""MATLAB `cross` for 3-vectors."""
mcross(a, b) = [a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1]]

"""MATLAB `sinc` is NOT the same as Chebfun's sinc; Julia's sinc(x) = sin(pi x)/(pi x)."""
nothing

# ------------------------------------------- default-dimension reductions ----
# MATLAB reductions such as sum(A), max(A), any(A) work along the first
# non-singleton dimension: a vector (row or column) reduces to a scalar, an
# n x m matrix (n > 1) reduces to a 1 x m row.  Julia's sum(A) reduces
# everything.  These helpers reproduce MATLAB exactly.
_mdefdim(A::AbstractMatrix) = size(A, 1) == 1 ? 2 : 1
_mdefdim(A::AbstractVector) = 1

function _mreduce(f, A::AbstractMatrix, dim)
    return f(A; dims = dim)
end
"""MATLAB `sum(A)` / `sum(A, dim)`."""
# ------------------------------------------------- MATLAB summation order ---
# MATLAB R2025a's sum of a column of length n adds sequentially for n <= 43,
# and for 44 <= n (up to at least 65537; larger sums are multithreaded) uses
# four interleaved accumulators (element i goes to accumulator mod(i-1,4)+1)
# that are added in order at the end, ((a1+a2)+a3)+a4.  (Determined by
# bitwise comparison with MATLAB on random data for n = 1:80 and up to
# 65537.)  Julia's sum is pairwise, which differs in the last bits.
function _msum(x::AbstractVector{T}) where {T<:Number}
    n = length(x)
    z = zero(float(T))
    if n <= 43
        s = z
        @inbounds for i in 1:n
            s += x[i]
        end
        return s
    end
    a1 = z; a2 = z; a3 = z; a4 = z
    i = 1
    @inbounds while i + 3 <= n
        a1 += x[i]; a2 += x[i+1]; a3 += x[i+2]; a4 += x[i+3]
        i += 4
    end
    @inbounds i <= n && (a1 += x[i]; i += 1)
    @inbounds i <= n && (a2 += x[i]; i += 1)
    @inbounds i <= n && (a3 += x[i]; i += 1)
    return ((a1 + a2) + a3) + a4
end
"""MATLAB `sum(A, 1)` (column sums, 1 x m) with MATLAB's summation order."""
_msumcols(A::AbstractMatrix) = reshape([_msum(view(A, :, j)) for j in axes(A, 2)], 1, :)
# MATLAB sum along dim 2: running sum over the columns (left to right).
function _msumrows(A::AbstractMatrix)
    out = zeros(float(eltype(A)), size(A, 1), 1)
    for j in axes(A, 2)
        @views out[:, 1] .+= A[:, j]
    end
    return out
end
msum(A::AbstractVector) = _msum(A)
msum(A::AbstractMatrix) = size(A, 1) == 1 ? _msum(vec(A)) : _msumcols(A)
msum(A::AbstractMatrix, dim::Integer) = dim == 1 ? _msumcols(A) : dim == 2 ? _msumrows(A) : float.(A)
msum(A::AbstractVector, dim::Integer) = dim == 1 ? _msum(A) : float.(reshape(A, :, 1))
msum(A::AbstractArray, dim::Integer) = sum(A; dims = dim)
msum(a::Number) = a
"""MATLAB `prod(A)`."""
mprod(A::AbstractVector) = prod(A)
mprod(A::AbstractMatrix) = size(A, 1) == 1 ? prod(A) : prod(A; dims = 1)
mprod(A::AbstractArray, dim::Integer) = prod(A; dims = dim)
"""MATLAB `mean(A)`."""
mmean(A::AbstractVector) = _msum(A) / length(A)
mmean(A::AbstractMatrix) = size(A, 1) == 1 ? _msum(vec(A)) / length(A) : _msumcols(A) ./ size(A, 1)
"""MATLAB `cumsum(A)` (along dim 1 unless A is a row)."""
mcumsum(A::AbstractVector) = cumsum(A)
mcumsum(A::AbstractMatrix) = size(A, 1) == 1 ? cumsum(A; dims = 2) : cumsum(A; dims = 1)
mcumsum(A::AbstractArray, dim::Integer) = cumsum(A; dims = dim)
"""MATLAB `any(A)` / `all(A)` (default dimension)."""
# MATLAB `any` ignores NaN entries (any(NaN) == false).
_mnz(x) = x != 0 && !isnan(x)
many(A::AbstractVector) = any(_mnz, A)
many(A::AbstractMatrix) = size(A, 1) == 1 ? any(_mnz, A) : mapslices(c -> any(_mnz, c), A; dims = 1)
mall(A::AbstractVector) = all(x -> x != 0, A)
mall(A::AbstractMatrix) = size(A, 1) == 1 ? all(x -> x != 0, A) : mapslices(c -> all(x -> x != 0, c), A; dims = 1)
"""MATLAB `if A` truth value: nonempty and all entries nonzero."""
mtrue(A::AbstractArray) = !isempty(A) && all(x -> x != 0, A)
mtrue(a::Number) = a != 0
mtrue(a::Bool) = a

"""MATLAB `max(A)` (1 argument): default dimension, NaNs ignored."""
mmax(A::AbstractVector) = mmaximum(A)
mmax(A::AbstractMatrix) = size(A, 1) == 1 ? mmaximum(vec(A)) : mmaximum(A; dims = 1)
mmin(A::AbstractVector) = mminimum(A)
mmin(A::AbstractMatrix) = size(A, 1) == 1 ? mminimum(vec(A)) : mminimum(A; dims = 1)
mmax(a::Number) = a
mmin(a::Number) = a
"""MATLAB `max(A, [], dim)`."""
mmaxdim(A::AbstractMatrix, dim::Integer) = mmaximum(A; dims = dim)
mmindim(A::AbstractMatrix, dim::Integer) = mminimum(A; dims = dim)

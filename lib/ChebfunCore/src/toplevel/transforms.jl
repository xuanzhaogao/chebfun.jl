# Static numeric transforms of @chebfun: dct.m, idct.m, dst.m, idst.m,
# ndct.m, dlt.m, idlt.m  (MATLAB `chebfun.dct(u, type)` -> `chebfun_dct(u, type)`).
#
# All transforms act on the columns of a matrix; a Vector input gives a
# Vector output.

_tomat(u::AbstractVector) = reshape(Base.has_offset_axes(u) ? collect(u) : u, :, 1)
_tomat(u::AbstractMatrix) = Base.has_offset_axes(u) ? collect(u) : u
_tomat(u::Number) = fill(u, 1, 1)
_fromat(y, u::AbstractVector) = vec(y)
_fromat(y, u) = y

const _CHEBFUN_DCT_KINDS = (FFTW.REDFT00, FFTW.REDFT10, FFTW.REDFT01, FFTW.REDFT11)
const _CHEBFUN_DST_KINDS = (FFTW.RODFT00, FFTW.RODFT10, FFTW.RODFT01, FFTW.RODFT11)
const _CHEBFUN_R2R_INVERSE = (1, 3, 2, 4)

function _chebfun_transform_scale(u::AbstractMatrix{T}, scale) where {T}
    return (T <: Union{Float32,ComplexF32} ? Float32(scale) : scale) .* u
end

# The compatibility FFT and Chebyshev helpers use double precision.
# Restore single precision after the fallback, keeping any real narrowing.
_chebfun_transform_precision(y, ::Type) = y
_chebfun_transform_precision(y::AbstractMatrix{S}, ::Type{T}) where
    {S,T<:Union{Float32,ComplexF32}} =
    convert(Matrix{S <: Complex ? ComplexF32 : Float32}, y)

function _chebfun_r2r(u, kind, sine::Bool, inverse::Bool)
    n = size(u, 1)
    # MATLAB's type-IV embedding uses a double-precision work array.
    if kind == 4 && eltype(u) <: Union{Float32,ComplexF32}
        u = Matrix{promote_type(eltype(u), Float64)}(u)
    end
    isempty(u) && return Matrix{float(eltype(u))}(u)
    eltype(u) <: Union{Float64,ComplexF64} && _fft_matlab_batching() && return nothing
    actual = inverse ? _CHEBFUN_R2R_INVERSE[kind] : kind
    kinds = sine ? _CHEBFUN_DST_KINDS : _CHEBFUN_DCT_KINDS
    scale = inverse ? inv(n + (kind == 1 ? (sine ? 1 : -1) : 0)) : 0.5
    if n == 1
        # Use the port's DCT-I narrowing before dividing by zero.
        !sine && inverse && kind == 1 && return nothing
        factor = actual == 4 ? sqrt(2.0) : actual == 3 || (!sine && actual == 1) ? 1.0 : 2.0
        y = _chebfun_transform_scale(u, scale * factor)
        if sine && kind == 1 && !isreal(u) && all(iszero ∘ real, u)
            return imag(y)
        end
        return narrowreal(y)
    end
    parity = actual == 2 ? :coefficients :
             actual == 3 || (!sine && actual == 1) ? :values : :none
    y = _r2r_transform(u, kinds[actual], scale; parity)
    y === nothing && return nothing
    if sine && kind == 1
        isreal(u) && return real(y)
        all(iszero ∘ real, u) && return imag(y)
    end
    return narrowreal(y)
end

"""
    y = chebfun_dct(u, type=2)

Port of @chebfun/dct.m: discrete cosine transform of type `type` (1..8) of
the columns of `u`, computed via the Chebyshev coefficient/value transforms.
"""
chebfun_dct(u, type::Integer = 2) = _fromat(_chebfun_dct(_tomat(u), type), u)

function _chebfun_dct(u::AbstractMatrix, type::Integer)
    if 1 <= type <= 4
        native = _chebfun_r2r(u, type, false, false)
        native === nothing || return native
    end
    n, m = size(u)
    T = float(eltype(u))
    if type == 1
        u = Matrix{T}(u)
        rows = unique([1, n])
        u[rows, :] = 0.5 .* u[rows, :]
        y = coeffs2vals(ChebTech2, u)
        y = y[end:-1:1, :]
    elseif type == 2
        y = (n / 2) .* vals2coeffs(ChebTech1, u[end:-1:1, :])
        y[1, :] = 2 .* y[1, :]
    elseif type == 3
        u = Matrix{T}(u)
        u[1, :] = 0.5 .* u[1, :]
        y = coeffs2vals(ChebTech1, u)
        y = y[end:-1:1, :]
    elseif type == 4
        # DCT-IV
        v = zeros(promote_type(T, Float64), 2n, m)
        v[2:2:end, :] = u
        y = _chebfun_dct(v, 3)
        y = y[1:n, :]
    elseif type == 5
        # DCT-V
        y = _chebfun_dct([2 .* u[1:1, :]; u[2:end, :]; zeros(T, n, m)], 1)
        y = y[1:2:end, :]
    elseif type == 6
        # DCT-VI
        y = _chebfun_dct([u; zeros(T, n - 1, m)], 2)
        y = y[1:2:end, :]
    elseif type == 7
        # DCT-VII
        v = zeros(promote_type(T, Float64), 2n - 1, m)
        v[1:2:end, :] = u
        v[1, :] = 2 .* v[1, :]
        y = _chebfun_dct(v, 3)
        y = y[1:n, :]
    elseif type == 8
        # DCT-VIII
        y = _chebfun_dct([u; zeros(T, n + 1, m)], 2)
        y = y[2:2:end, :]
    else
        cheb_error("CHEBEFUN:CHEBFUN:dct:type", "Unknown DCT type.")
    end
    return 1 <= type <= 3 ? _chebfun_transform_precision(y, T) : y
end

"""
    y = chebfun_idct(u, type=2)

Port of @chebfun/idct.m: inverse discrete cosine transform of type 1..8.
"""
chebfun_idct(u, type::Integer = 2) = _fromat(_chebfun_idct(_tomat(u), type), u)

function _chebfun_idct(u::AbstractMatrix, type::Integer)
    if 1 <= type <= 4
        native = _chebfun_r2r(u, type, false, true)
        native === nothing || return native
    end
    n, m = size(u)
    T = float(eltype(u))
    if type == 1
        v = _chebfun_dct(u, 1)
        if n == 1 && eltype(v) <: Complex
            # MATLAB preserves a zero component in a nonzero complex
            # entry when scaling by Inf. A zero entry gives real NaN.
            inf = oftype(real(zero(eltype(v))), Inf)
            return map(v) do z
                re, imaginary = reim(z)
                iszero(imaginary) && return complex(inf * re, imaginary)
                return complex(iszero(re) ? re : inf * re, inf * imaginary)
            end
        end
        y = _chebfun_transform_scale(v, 2 / (n - 1))
    elseif type == 2
        y = _chebfun_transform_scale(_chebfun_dct(u, 3), 2 / n)
    elseif type == 3
        y = _chebfun_transform_scale(_chebfun_dct(u, 2), 2 / n)
    elseif type == 4
        y = _chebfun_transform_scale(_chebfun_dct(u, 4), 2 / n)
    elseif type == 5
        u = Matrix{T}(u)
        u[1, :] = u[1, :] ./ 2
        y = _chebfun_transform_scale(_chebfun_dct(u, 5), 4 / (2n - 1))
        y[1, :] = y[1, :] ./ 2
    elseif type == 6
        u = Matrix{T}(u)
        u[1, :] = u[1, :] ./ 2
        y = _chebfun_transform_scale(_chebfun_dct(u, 7), 4 / (2n - 1))
        y[end, :] = y[end, :] ./ 2
    elseif type == 7
        u = Matrix{T}(u)
        u[end, :] = u[end, :] ./ 2
        y = _chebfun_transform_scale(_chebfun_dct(u, 6), 4 / (2n - 1))
        y[1, :] = y[1, :] ./ 2
    elseif type == 8
        y = _chebfun_transform_scale(_chebfun_dct(u, 8), 4 / (2n + 1))
    else
        cheb_error("CHEBEFUN:CHEBFUN:idct:type", "Unknown IDCT type.")
    end
    return y
end

"""
    y = chebfun_dst(u, type=1)

Port of @chebfun/dst.m: discrete sine transform of type 1..8.
"""
chebfun_dst(u, type::Integer = 1) = _fromat(_chebfun_dst(_tomat(u), type), u)

function _chebfun_dst(u::AbstractMatrix, type::Integer)
    if 1 <= type <= 4
        native = _chebfun_r2r(u, type, true, false)
        native === nothing || return native
    end
    n, m = size(u)
    T = float(eltype(u))
    if type == 1
        Z = zeros(T, 1, m)
        y = mfft([Z; u; Z; -u[end:-1:1, :]], nothing, 1)
        y = -im .* (y[2n+2:-1:n+3, :] ./ 2)
        if isreal(u)
            y = real(y)
        elseif isreal(im .* u)
            y = imag(y)
        end
        y = _chebfun_transform_precision(y, T)
    elseif type == 2
        u = Matrix{T}(u)
        u[1:2:end, :] = -u[1:2:end, :]
        y = _chebfun_dct(u[end:-1:1, :], 2)
        y[1:2:end, :] = -y[1:2:end, :]
        y = y[end:-1:1, :]
    elseif type == 3
        u = Matrix{T}(u)
        u[1:2:end, :] = -u[1:2:end, :]
        y = _chebfun_dct(u[end:-1:1, :], 3)
        y[1:2:end, :] = -y[1:2:end, :]
        y = y[end:-1:1, :]
    elseif type == 4
        y = _chebfun_dct(u[end:-1:1, :], 4)
        y[2:2:end, :] = -y[2:2:end, :]
    elseif type == 5
        y = _chebfun_dst([u; zeros(T, n, m)], 1)
        y = y[2:2:end, :]
    elseif type == 6
        y = zeros(promote_type(T, Float64), 2n, m)
        y[1:2:end, :] = u
        y = _chebfun_dst(y, 1)
        y = y[1:n, :]
    elseif type == 7
        y = _chebfun_dst([u; zeros(T, n, m)], 1)
        y = y[1:2:end, :]
    elseif type == 8
        y = _chebfun_dst([u; zeros(T, n + 1, m)], 2)
        y = y[1:2:2n, :]
    else
        cheb_error("CHEBEFUN:CHEBFUN:dct:type", "Unknown DST type.")
    end
    return y
end

"""
    y = chebfun_idst(u, type=1)

Port of @chebfun/idst.m: inverse discrete sine transform of type 1..7.
"""
chebfun_idst(u, type::Integer = 1) = _fromat(_chebfun_idst(_tomat(u), type), u)

function _chebfun_idst(u::AbstractMatrix, type::Integer)
    if 1 <= type <= 4
        native = _chebfun_r2r(u, type, true, true)
        native === nothing || return native
    end
    n, m = size(u)
    if type == 1
        y = _chebfun_transform_scale(_chebfun_dst(u, 1), 2 / (n + 1))
    elseif type == 2
        y = _chebfun_transform_scale(_chebfun_dst(u, 3), 2 / n)
    elseif type == 3
        y = _chebfun_transform_scale(_chebfun_dst(u, 2), 2 / n)
    elseif type == 4
        y = _chebfun_transform_scale(_chebfun_dst(u, 4), 2 / n)
    elseif type == 5
        y = _chebfun_transform_scale(_chebfun_dst(u, 5), 4 / (2n + 1))
    elseif type == 6
        y = _chebfun_transform_scale(_chebfun_dst(u, 7), 4 / (2n + 1))
    elseif type == 7
        y = _chebfun_transform_scale(_chebfun_dst(u, 6), 4 / (2n + 1))
    elseif type == 8
        cheb_error("CHEBFUN:CHEBFUN:IDST:EIGHT", "Not implemented")
    else
        cheb_error("CHEBFUN:CHEBFUN:idct:type", "Unknown IDST type.")
    end
    return y
end

# ----------------------------------------------------------------- NDCT ----

"""
    vals = chebfun_ndct(coeffs)            (evaluate at the Legendre points)
    vals = chebfun_ndct(x, coeffs)
    vals = chebfun_ndct(x, coeffs, th)     (th = acos(x), more accurate)

Port of @chebfun/ndct.m: nonuniform discrete cosine transform, i.e. fast
evaluation of the Chebyshev series with coefficients `coeffs` (n x m) at the
points `x` (Townsend's Taylor/Bessel-based algorithm).  Returns a
length(x) x m Matrix (a Vector if `coeffs` is a Vector).
"""
function chebfun_ndct(coeffs::AbstractVecOrMat)
    x, _, _, th = legpts(size(coeffs, 1); nargout = 4)
    return chebfun_ndct(x, coeffs, th)
end

function chebfun_ndct(x, coeffs::AbstractVecOrMat, th = nothing)
    C0 = _tomat(coeffs)
    n, m = size(C0)
    xv = x isa Number ? [x] : x
    if th === nothing
        th = real.(macos(xv) ./ 2 ./ pi)
    else
        th = real.(th ./ 2 ./ pi)
    end
    if th isa AbstractMatrix && size(th, 2) > 1
        cheb_warn("CHEBFUN:CHEBTECH:fastChebyshevEval:xDim",
                  "Evaluation points should be a column vector.")
    end
    th = vec(th)

    # Make a vector of coefficients for the Fourier series:
    c = Matrix{eltype(float(C0))}(C0)
    c[2:end, :] = c[2:end, :] ./ 2
    c = [c[end:-1:2, :]; c]
    N = 2n - 1

    # Fixed parameter (see [1]):
    K = 16

    # Algorithmic parameters:
    s = mround.(N .* th)
    t = Int.(mod.(s, N)) .+ 1
    ds = 2 .* (N .* th .- s)

    # Compute the low rank approximation to the matrix of exponentials:
    U = _ndct_ChebP(K - 1, ds) * _NDCT_BESSELCOEFFS[1:K, 1:K]
    k = 2 .* collect(-(n-1):(n-1)) ./ (2n - 1)
    V = _ndct_ChebP(K - 1, k)

    # Low rank approximation for exponentials times FFT for Fourier coeffs:
    vals = zeros(ComplexF64, length(th), m)
    for l in 1:m
        Cl = c[:, l] .* V
        tmp1 = ifftshift(Cl, 1)
        tmp2 = mfft(tmp1, nothing, 1)
        vals[:, l] = vec(sum(U .* tmp2[t, :]; dims = 2))
    end

    if isreal(C0)
        out = real(vals)
    elseif isreal(im .* C0)
        out = imag(vals)
    else
        out = vals
    end
    return coeffs isa AbstractVector ? vec(out) : out
end

function _ndct_ChebP(n, x)
    # Evaluate Chebyshev polynomials of degree 0,...,n at points x:
    N = length(x)
    T = zeros(N, n + 1)
    T[:, 1] .= 1
    if n == 0
        return T
    end
    T[:, 2] = x
    twoX = 2 .* x
    for k in 2:n
        T[:, k+1] = twoX .* T[:, k] .- T[:, k-1]
    end
    return T
end

const _NDCT_BESSELCOEFFS = ComplexF64[
    0.725276916440514 0 -0.263810811846140 0 0.010721845410224 0 -0.000188568764214 0 0.000001845983729 0 -0.000000011505371 0 0.000000000049650 0 -0.000000000000157 0
    0 -1.237209415222620im 0 0.106368016662154im 0 -0.002843803888523im 0 0.000037314601460im 0 -0.000000291470262im 0 0.000000001511615im 0 -0.000000000005586im 0 0.000000000000015im
    -0.263810811846140 0 -0.249420239398158 0 0.014106236744931 0 -0.000281370589589 0 0.000002945880969 0 -0.000000019147182 0 0.000000000085036 0 -0.000000000000275 0
    0 0.106368016662154im 0 0.033077433013562im 0 -0.001395694044102im 0 0.000022213402600im 0 -0.000000193519978im 0 0.000000001077127im 0 -0.000000000004183im 0 0.000000000000012im
    0.010721845410224 0 0.014106236744931 0 0.003272735109015 0 -0.000110186049486 0 0.000001459236547 0 -0.000000010886489 0 0.000000000052987 0 -0.000000000000183 0
    0 -0.002843803888523im 0 -0.001395694044102im 0 -0.000258373068366im 0 0.000007238310730im 0 -0.000000082089523im 0 0.000000000535538im 0 -0.000000000002316im 0 0.000000000000007im
    -1.885687642135953e-04 0 -2.813705895892196e-04 0 -1.101860494855995e-04 0 -1.697297037000288e-05 0 4.071920170840575e-07 0 -4.038224124439603e-09 0 2.340743035825754e-11 0 -9.107573296934322e-14 0
    0 3.731460145969448e-05im 0 2.221340260014939e-05im 0 7.238310730031504e-06im 0 9.548164341984993e-07im 0 -2.003096829508016e-08im 0 1.765036265437698e-10im 0 -9.204996298527833e-13im 0 3.255202808838026e-15im
    1.845983728936490e-06 0 2.945880968932915e-06 0 1.459236547111028e-06 0 4.071920170840575e-07 0 4.697021778082508e-08 0 -8.755181580605211e-10 0 6.941023444886516e-12 0 -3.290023459530936e-14 0
    0 -2.914702622193488e-07im 0 -1.935199775867226e-07im 0 -8.208952270529682e-08im 0 -2.003096829508016e-08im 0 -2.052985055408922e-09im 0 3.442984249400081e-11im 0 -2.480840754980324e-13im 0 1.077723939077946e-15im
    -1.150537142155097e-08 0 -1.914718184703716e-08 0 -1.088648898321836e-08 0 -4.038224124439603e-09 0 -8.755181580605211e-10 0 -8.073385051984342e-11 0 1.230581586777325e-12 0 -8.126572662991549e-15 0
    0 1.511615196341062e-09im 0 1.077126955246971e-09im 0 5.355382878799667e-10im 0 1.765036265437698e-10im 0 3.442984249400081e-11im 0 2.885566203117638e-12im 0 -4.031057077166038e-14im 0 2.456927663965262e-16im
    4.965029850164547e-11 0 8.503608974664060e-11 0 5.298703065162090e-11 0 2.340743035825754e-11 0 6.941023444886516e-12 0 1.230581586777325e-12 0 9.452345289165531e-14 0 -1.218719878432285e-15 0
    0 -5.586166703739336e-12im 0 -4.183174389936338e-12im 0 -2.315969292837316e-12im 0 -9.204996298527833e-13im 0 -2.480840754980324e-13im 0 -4.031057077166038e-14im 0 2.857751919953105e-15im 0 0
    -1.571252307825089e-13 0 -2.747999062823869e-13 0 -1.828391460048661e-13 0 -9.107573296934322e-14 0 -3.290023459530936e-14 0 -8.126572662991549e-15 0 -1.218719878432285e-15 0 0 0
    0 1.545890088268538e-14im 0 1.201101735269839e-14im 0 7.190168405679147e-15im 0 3.255202808838026e-15im 0 1.077723939077946e-15im 0 2.456927663965262e-16im 0 0 0 0
]

# ------------------------------------------------------------ DLT / IDLT ----

"""
    v = chebfun_dlt(c)

Port of @chebfun/dlt.m: discrete Legendre transform -- evaluates the Legendre
series with coefficients `c` (n x m) at the n Legendre points.  Direct
recurrence for n < 5000, otherwise leg2cheb + an asymptotic NDCT.
"""
function chebfun_dlt(c::AbstractVecOrMat)
    C = _tomat(c)
    N = size(C, 1)
    if N == 0
        v = C
    elseif N < 5000      # <-- Determined experimentally.
        v = _dlt_direct(C)
    else
        c_cheb = leg2cheb(C)
        v = _dlt_ndct_legpts(_tomat(c_cheb))
    end
    return _fromat(v, c)
end

function _dlt_direct(c)
    N = size(c, 1)
    if N == 1
        return 1 .+ 0 .* c
    end
    x = legpts(N)
    v = repeat(c[1:1, :], length(x), 1) .+ transpose(c[2, :]) .* x
    Pm1 = 1 .+ 0 .* x
    P = x                       # P_0 and P_1.
    for n in 1:(N-2)            # Recurrence relation.
        Pp1 = (2 - 1 / (n + 1)) .* (P .* x) .- (1 - 1 / (n + 1)) .* Pm1
        Pm1 = P
        P = Pp1
        v = v .+ transpose(c[n+2, :]) .* P
    end
    return v
end

# Setup for the Legendre/Chebyshev angle differences used by the NDCTs:
function _dlt_dt(n)
    _, _, _, t_leg = legpts(n; nargout = 4)    # Legendre grid (in theta)
    t_leg = t_leg[end:-1:1]                    # Get right-left ordering
    t_cheb = (collect(0:n-1) .+ 0.5) .* pi ./ n  # Chebyshev nodes (in theta space)
    dt = (t_leg .- t_cheb)                     # (t_leg - t_cheb)
    dt[n:-1:cld(n + 1, 2)] = -dt[1:cld(n, 2)]  # More accurate near t = 0
    return dt
end

function _dlt_ndct_legpts(c)
    tol = eps()                       # Tolerance
    L = 18                            # Max number of terms in series
    n, m = size(c)
    nn = collect(0.0:n-1)             # Transform size (Float: avoids Int overflow)
    dt = _dlt_dt(n)
    dt = repeat(dt, 1, m)
    nn = repeat(nn, 1, m)             # Support matrix input.
    Dt = 1
    scl = 1
    v = _dlt_dct3_scaled(c)           # ell = 0 term
    for l in 1:(L-1)                  # Remaining terms in sum
        c = nn .* c
        Dt = Dt .* dt
        scl = scl * l                 # Update terms
        sgn = (-1)^fld(l + 1, 2)      # +--++--
        if isodd(l)
            dv = (sgn / scl) .* Dt .* _dlt_dst3_shifted(c)   # Sine terms
        else
            dv = (sgn / scl) .* Dt .* _dlt_dct3_scaled(c)    # Cosine terms
        end
        v = v .+ dv
        if mnorm(dv, Inf) < tol
            break
        end
    end
    v = v[end:-1:1, :]                # Return to left-right ordering
    if isreal(c)
        v = real(v)
    elseif isreal(im .* c)
        v = imag(v)
    end
    return v
end

function _dlt_dct3_scaled(c)
    c = copy(c)
    c[1, :] = 2 .* c[1, :]            # Scale first coefficient
    return _chebfun_dct(c, 3)         # Compute DCT-III
end

function _dlt_dst3_shifted(c)
    c = [c[2:end, :]; zeros(eltype(c), 1, size(c, 2))]   # Shift first coefficient
    return _chebfun_dst(c, 3)                            # Compute DST-III.
end

"""
    c = chebfun_idlt(v)

Port of @chebfun/idlt.m: inverse discrete Legendre transform -- the Legendre
coefficients of the polynomial with values `v` (n x m) at the n Legendre
points.
"""
function chebfun_idlt(f::AbstractVecOrMat)
    F = _tomat(f)
    N = size(F, 1)
    if N == 0
        c = F
    elseif N < 5000      # <-- Determined experimentally.
        c = _idlt_direct(F)
    else
        n = N
        _, w = legpts(n; nargout = 2)                 # Legendre weights
        wf = w .* F                                   # Scale by weights
        c = _idlt_ndct_transpose(wf)                  # NDCT transpose
        c = _tomat(leg2cheb(c, "transpose"))          # LEG2CHEB transpose
        c = (collect(0:n-1) .+ 0.5) .* c              # Scaling
    end
    return _fromat(c, f)
end

function _idlt_direct(c)
    N = size(c, 1)
    if N == 1
        return 1 .+ 0 .* c
    end
    x, w = legpts(N; nargout = 2)
    c = w .* c                                    # Scale by weights
    Pm1 = 1 .+ 0 .* x
    P = x                                         # P_0 and P_1.
    v = zeros(eltype(float(c)), size(c))
    v[1, :] = sum(c; dims = 1)
    v[2, :] = transpose(x) * c
    for n in 1:(N-2)                              # Recurrence relation:
        Pp1 = (2 - 1 / (n + 1)) .* (P .* x) .- (1 - 1 / (n + 1)) .* Pm1
        Pm1 = P
        P = Pp1
        v[n+2, :] = transpose(P) * c
    end
    v = (collect(0:N-1) .+ 0.5) .* v              # Scaling
    return v
end

function _idlt_ndct_transpose(f)
    tol = eps()                       # Tolerance
    L = 18                            # Max number of terms in series
    n, m = size(f)
    nn = collect(0.0:n-1)             # Transform size (Float: avoids Int overflow)
    f = f[end:-1:1, :]                # Get right-left ordering
    dt = _dlt_dt(n)
    dt = repeat(dt, 1, m)
    nn = repeat(nn, 1, m)             # Support matrix input
    NN = 1
    scl = 1
    sgn = -1                          # Initialise
    c = _chebfun_dct(f, 2)            # ell = 0 term
    for l in 1:(L-1)                  # Remaining terms in sum
        f = dt .* f
        NN = nn .* NN
        scl = scl * l                 # Update terms
        if isodd(l)
            dc = (sgn / scl) .* NN .* _idlt_dst3_shifted_transpose(f)   # Sine terms
        else
            dc = (sgn / scl) .* NN .* _chebfun_dct(f, 2)                # Cosine terms
        end
        if l / 2 == mround(l / 2)
            sgn = -sgn                # +--++--.
        end
        c = c .+ dc
        if mnorm(dc, Inf) < tol
            break
        end
    end
    if isreal(f)
        c = real(c)
    elseif isreal(im .* f)
        c = imag(c)
    end
    return c
end

function _idlt_dst3_shifted_transpose(c)
    v = _chebfun_dst(c, 2)
    return [zeros(eltype(v), 1, size(c, 2)); v[1:end-1, :]]
end

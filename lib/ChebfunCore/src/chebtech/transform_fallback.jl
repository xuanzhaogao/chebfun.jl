# The compatibility FFT is double precision. Native single-precision
# Chebyshev transforms also need a path on a guarded r2r plan miss.
_chebtech_fftcols(u; inverse=false, matlab_batch=false, threading=_execution_threading()) =
    _fftcols(u; inverse, matlab_batch, threading)

function _chebtech_fftcols(u::AbstractMatrix{<:Union{Float32,ComplexF32}};
                           inverse=false, matlab_batch=false, threading=true)
    out = Matrix{ComplexF32}(undef, size(u))
    for (j, col) in enumerate(eachcol(u))
        out[:, j] = _chebtech_fft32!(Vector{ComplexF32}(col), inverse)
    end
    return out
end

_chebtech_fft32_roots(n) = [cispi(Float32(-2k) / Float32(n)) for k in 0:n÷2-1]

function _chebtech_fft32_scale(x, bits)
    scale = ldexp(1.0f0, -bits)
    limit = floatmax(Float32) * scale
    return any(z -> max(abs(real(z)), abs(imag(z))) > limit, x) ? scale : 1.0f0
end

# Reuse the serial FFT butterfly. For non-power-of-two sizes use Bluestein's
# convolution with twiddles and work arrays at the input precision.
function _chebtech_fft32!(x::Vector{ComplexF32}, inverse::Bool)
    n = length(x)
    normalization = inverse ? Float32(n) : 1.0f0
    if ispow2(n)
        scale = _chebtech_fft32_scale(x, trailing_zeros(n) + 2)
        scale == 1 || (x .*= scale)
        _fft_serial_radix2!(x, _chebtech_fft32_roots(n), inverse)
        x ./= normalization * scale
        return x
    end

    m = nextpow(2, 2n - 1)
    scale = _chebtech_fft32_scale(x, 3trailing_zeros(m) + 3)
    sign = inverse ? 1 : -1
    chirp = [cispi(Float32(sign * mod(widemul(k, k), 2n)) / Float32(n)) for k in 0:n-1]
    roots = _chebtech_fft32_roots(m)
    a = zeros(ComplexF32, m)
    b = zeros(ComplexF32, m)
    b[1] = 1
    @inbounds for k in 1:n
        a[k] = (x[k] * scale) * chirp[k]
    end
    @inbounds for k in 2:n
        b[k] = b[m-k+2] = conj(chirp[k])
    end
    _fft_serial_radix2!(a, roots, false)
    _fft_serial_radix2!(b, roots, false)
    a .*= b
    _fft_serial_radix2!(a, roots, true)
    @inbounds for k in 1:n
        x[k] = ((a[k] / Float32(m)) * chirp[k]) / (normalization * scale)
    end
    return x
end

_chebtech1_fft_rotation(k, n, ::Type{Float64}) = _chebtech1_rotation(k * pi / (2n))
_chebtech1_fft_rotation(k, n, ::Type{Float32}) = cispi(Float32(k) / Float32(2n))

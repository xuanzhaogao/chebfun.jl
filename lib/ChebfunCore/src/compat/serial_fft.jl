# Cooley–Tukey radix-2 FFT, with Bluestein reduction at other lengths.
# This path must be independent of the FFTW planner and threaded BLAS.
function _fft_serial_radix2!(x, roots, backward::Bool)
    n = length(x)
    j = 0
    @inbounds for i in 0:n-2
        if i < j
            x[i+1], x[j+1] = x[j+1], x[i+1]
        end
        bit = n >>> 1
        while j & bit != 0
            j ⊻= bit
            bit >>>= 1
        end
        j ⊻= bit
    end

    half = 1
    while half < n
        stride = n ÷ (2half)
        @inbounds for start in 1:2half:n, k in 0:half-1
            w = roots[k*stride+1]
            b = (backward ? conj(w) : w) * x[start+k+half]
            a = x[start+k]
            x[start+k] = a + b
            x[start+k+half] = a - b
        end
        half *= 2
    end
    return x
end

_fft_serial_roots(n) = [cispi(-2k / n) for k in 0:n÷2-1]

function _fft_serial_input_scale(x, growth_bits)
    # Leave ordinary inputs untouched. A power-of-two scale provides
    # headroom without rounding normal components.
    scale = ldexp(1.0, -growth_bits)
    limit = floatmax(Float64) * scale
    return any(z -> max(abs(real(z)), abs(imag(z))) > limit, x) ? scale : 1.0
end

function _fft_serial_dft(x::Vector{ComplexF64}, backward::Bool)
    n = length(x)
    # The zeroth sample has unit phase at every frequency. Bypass scaling
    # and chirp convolution for an impulse there to preserve both parts.
    if isfinite(x[1]) && all(iszero, view(x, 2:n))
        return fill!(x, x[1])
    end
    if ispow2(n)
        scale = _fft_serial_input_scale(x, trailing_zeros(n) + 2)
        scale != 1 && (x .*= scale)
        _fft_serial_radix2!(x, _fft_serial_roots(n), backward)
        scale != 1 && (x ./= scale)
        return x
    end

    # jk = (j²+k²−(j−k)²)/2. Reduce the square modulo 2n before
    # converting the angle to floating point to keep chirps accurate.
    m = nextpow(2, 2n - 1)
    # Both forward FFTs and the unnormalized backward FFT can each
    # grow by up to m before the convolution is divided by m.
    scale = _fft_serial_input_scale(x, 3trailing_zeros(m) + 3)
    roots = _fft_serial_roots(m)
    sign = backward ? 1 : -1
    chirps = [cispi(sign * mod(widemul(k, k), 2n) / n) for k in 0:n-1]
    a = zeros(ComplexF64, m)
    b = zeros(ComplexF64, m)
    b[1] = 1
    @inbounds for k in 1:n
        a[k] = (x[k] * scale) * chirps[k]
    end
    @inbounds for k in 2:n
        b[k] = b[m-k+2] = conj(chirps[k])
    end
    _fft_serial_radix2!(a, roots, false)
    _fft_serial_radix2!(b, roots, false)
    a .*= b
    _fft_serial_radix2!(a, roots, true)
    @inbounds for k in 1:n
        x[k] = ((a[k] / m) * chirps[k]) / scale
    end
    return x
end

function _fft_serial(kind::Symbol, n::Int, x::AbstractVector)
    if kind === :c2r
        full = Vector{ComplexF64}(undef, n)
        h = n ÷ 2 + 1
        full[1] = real(x[1])
        @inbounds for k in 2:h
            full[k] = x[k]
        end
        iseven(n) && (full[h] = real(full[h]))
        @inbounds for k in h+1:n
            full[k] = conj(full[n-k+2])
        end
        return real.(_fft_serial_dft(full, true))
    end

    full = _fft_serial_dft(Vector{ComplexF64}(x), kind === :bwd)
    if kind === :r2c
        resize!(full, n ÷ 2 + 1)
    end
    if kind !== :bwd && _fft_isconjsym(x) && all(isfinite, x)
        # Circular conjugate symmetry makes the full forward DFT real.
        # Project away roundoff before mfft decides the output type.
        full .= real.(full)
    elseif kind === :r2c
        full[1] = complex(real(full[1]))
        iseven(n) && (full[end] = complex(real(full[end])))
    end
    return full
end

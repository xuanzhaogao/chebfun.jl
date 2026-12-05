# Centered Fourier transforms with TrigTech's phase and symmetry corrections.
# Plans and scratch are leased by the caller before spawning any tasks.
const _TrigTechFFTKey = Tuple{DataType,Symbol,Int,Int,Int}
@static if VERSION >= v"1.12"
    const _trigtech_fft_cache = Base.OncePerProcess(_FFTWorkspaceCache{_TrigTechFFTKey,_FFTWorkspace})
else
    _trigtech_fft_cache() = nothing
end

struct _TrigTechExecution
    workers::Int
    threading::Bool
end

function _trigtech_execution(options::ExecutionOptions=ExecutionOptions())
    threading = _execution_threading(options)
    return _TrigTechExecution(threading ? Threads.nthreads(:default) : 1, threading)
end

_trigtech_mid(n) = n ÷ 2 + 1
_trigtech_phase(k, ::Type{R}) where {R} = iseven(k) ? one(R) : -one(R)
_trigtech_nodes(n, ::Type{Float64}) = trigpts(TrigTech, n)
function _trigtech_nodes(n, ::Type{Float32})
    n == 0 && return Float32[]
    step = inv(Float32(n))
    x = Float32[k * step for k in -n:2:n-2]
    x[1] = -1.0f0
    return x
end

function _trigtech_transform(x::AbstractVector, direction, policy)
    return vec(_trigtech_transform(_tomat(x), direction, policy))
end

function _trigtech_fft_lease(cache, prefix, ::Type{Tin}, ::Type{Tout}, points) where {Tin,Tout}
    _, kind, n, _ = prefix
    return _fft_lease(cache, prefix, points) do num_threads
        _fft_plan_buffers(kind, n, Tin, Tout, num_threads)
    end
end

function _trigtech_fft_columns!(apply!::F, out, input, kind, ::Type{Tin}, ::Type{Tout},
                               policy) where {F,Tin,Tout}
    n, m = size(input)
    cache = _trigtech_fft_cache()
    R = real(Tout)
    # Each chunk reuses one column's buffers. Keep the serial plan and exactly
    # the same arithmetic order in each column at every thread count.
    chunks = min(policy.workers, m, length(input) ÷ 32768)
    if chunks >= 2 && n >= 4096 && length(input) >= 262144
        keys = _TrigTechFFTKey[]
        works = _FFTWorkspace[]
        try
            for j in 1:chunks
                work, key = _trigtech_fft_lease(cache, (R, kind, n, j), Tin, Tout, 0)
                work === nothing && break
                push!(keys, key)
                push!(works, work)
            end
            if length(works) == chunks
                @sync for (j, work) in enumerate(works)
                    cols = (fld((j-1)*m, chunks)+1):fld(j*m, chunks)
                    Threads.@spawn _trigtech_fft_chunk!(apply!, out, input, work, cols, kind)
                end
                return out
            end
        finally
            for (key, work) in zip(keys, works)
                _fft_return(cache, key, work)
            end
        end
    end
    work, key = _trigtech_fft_lease(cache, (R, kind, n, 0), Tin, Tout, policy.threading ? n : 0)
    try
        _trigtech_fft_chunk!(apply!, out, input, work, 1:m, kind)
        return out
    finally
        work === nothing || _fft_return(cache, key, work)
    end
end

function _trigtech_fft_chunk!(apply!::F, out, input, work, cols, kind) where {F}
    for j in cols
        apply!(view(out, :, j), view(input, :, j), work, kind)
    end
    return out
end

function _trigtech_fft_column(work::_FFTWorkspace, x, kind, n)
    copyto!(work.input, 1, x, 1, length(work.input))
    mul!(work.output, work.plan, work.input)
    return work.output
end
_trigtech_fft_column(::Nothing, x::AbstractVector{T}, kind, n) where {T<:Union{Float64,ComplexF64}} =
    _fft_serial(kind, n, x)

function _trigtech_fft_column(::Nothing, x::AbstractVector{T}, kind, n) where {T<:Union{Float32,ComplexF32}}
    y = _chebtech_fft32!(Vector{ComplexF32}(x), kind === :bwd)
    if kind === :r2c
        resize!(y, n ÷ 2 + 1)
        y[1] = complex(real(y[1]))
        iseven(n) && (y[end] = complex(real(y[end])))
    elseif kind === :bwd
        # Step 2's single-precision fallback already normalizes the inverse.
        y .*= Float32(n)
    end
    return y
end

function _trigtech_forward_finish!(dest::AbstractVector{Complex{R}}, x, raw, half) where {R}
    n = length(dest)
    mid = _trigtech_mid(n)
    herm = skew = true
    @inbounds for i in 1:mid
        j = i == 1 ? 1 : n-i+2
        a, b = x[i], conj(x[j])
        herm &= isfinite(a) && a == b
        skew &= isfinite(a) && a == -b
    end
    scale = inv(R(n))
    @inbounds for i in 1:n
        k = i - mid
        idx = k >= 0 ? k+1 : k+n+1
        z = half && idx > length(raw) ? conj(raw[n-idx+2]) : raw[idx]
        re = skew ? zero(R) : scale * real(z)
        im = herm ? zero(R) : scale * imag(z)
        phase = _trigtech_phase(k, R)
        dest[i] = complex(re * phase - zero(R) * im, im * phase + zero(R))
    end
    return dest
end

function _trigtech_forward_column!(dest, x, work, kind)
    raw = _trigtech_fft_column(work, x, kind, length(dest))
    return _trigtech_forward_finish!(dest, x, raw, kind === :r2c)
end

function _trigtech_transform(x::AbstractMatrix{T}, ::Val{true}, policy) where {T<:_R2RNumber}
    R = real(T)
    n = size(x, 1)
    (n <= 1 || isempty(x)) && return Matrix{Complex{R}}(x)
    dest = Matrix{Complex{R}}(undef, size(x))
    if R === Float64 && _fft_matlab_batching()
        raw = _tt_fft(x)
        for j in axes(x, 2)
            _trigtech_forward_finish!(view(dest, :, j), view(x, :, j), view(raw, :, j), false)
        end
        return dest
    end
    kind = T <: Real ? :r2c : :fwd
    return _trigtech_fft_columns!(_trigtech_forward_column!, dest, x, kind, T, Complex{R}, policy)
end

function _trigtech_inverse_input!(buf, c::AbstractVector{T}) where {T}
    n = length(c)
    mid = _trigtech_mid(n)
    R = real(T)
    herm = skew = true
    @inbounds for i in 1:n
        k = i - mid
        j = k >= 0 ? k+1 : k+n+1
        z = c[i]
        herm &= isfinite(real(z)) && iszero(imag(z))
        skew &= isfinite(imag(z)) && iszero(real(z))
        j <= length(buf) && (buf[j] = R(n) * (z * _trigtech_phase(k, R)))
    end
    return herm, skew
end

function _trigtech_inverse_cleanup!(dest, herm, skew)
    n = length(dest)
    if herm || skew
        @inbounds for i in 1:_trigtech_mid(n)
            j = i == 1 ? 1 : n-i+2
            a, b = dest[i], conj(dest[j])
            v = herm && !skew ? (a + b) / 2 : (a - b) / 2
            dest[i] = v
            i == j || (dest[j] = herm && !skew ? conj(v) : -conj(v))
        end
    end
    return dest
end

function _trigtech_inverse_column!(dest, c, work::_FFTWorkspace, kind)
    herm, skew = _trigtech_inverse_input!(work.input, c)
    mul!(work.output, work.plan, work.input)
    _trigtech_inverse_finish!(dest, work.output, herm, skew)
    return dest
end

function _trigtech_inverse_column!(dest::AbstractVector{T}, c, ::Nothing, kind) where {T}
    n = length(dest)
    buf = Vector{T}(undef, n)
    herm, skew = _trigtech_inverse_input!(buf, c)
    raw = _trigtech_fft_column(nothing, buf, kind, n)
    return _trigtech_inverse_finish!(dest, raw, herm, skew)
end

function _trigtech_inverse_finish!(dest, raw, herm, skew)
    n = real(eltype(dest))(length(dest))
    @inbounds @simd for i in eachindex(dest, raw)
        dest[i] = raw[i] / n
    end
    return _trigtech_inverse_cleanup!(dest, herm, skew)
end

function _trigtech_conjugate_modes(c)
    n = length(c)
    mid = _trigtech_mid(n)
    isreal(c[mid]) || return false
    iseven(n) && !isreal(c[1]) && return false
    @inbounds for i in 1:(n-1)÷2
        c[mid+i] == conj(c[mid-i]) || return false
    end
    return true
end

function _trigtech_transform(c::AbstractMatrix{T}, ::Val{false}, policy) where {T<:_R2RNumber}
    R = real(T)
    n = size(c, 1)
    (n <= 1 || isempty(c)) && return Matrix{Complex{R}}(c)
    dest = Matrix{Complex{R}}(undef, size(c))
    if R === Float64 && _fft_matlab_batching()
        for j in axes(c, 2)
            _trigtech_inverse_input!(view(dest, :, j), view(c, :, j))
        end
        raw = _tt_ifft(dest)
        for j in axes(c, 2)
            col = view(c, :, j)
            v = view(dest, :, j)
            copyto!(v, view(raw, :, j))
            _trigtech_inverse_cleanup!(v, all(isreal, col), all(iszero ∘ real, col))
        end
        return dest
    end
    symm = all(_trigtech_conjugate_modes, eachcol(c))
    # The compatibility inverse uses a full DFT for conjugate-symmetric
    # power-of-two data on bundled FFTW and projects the output to real.
    if symm && !ispow2(n) && R === Float64
        return _trigtech_fft_columns!(_trigtech_inverse_column!, dest, c, :c2r, Complex{R}, R, policy)
    end
    _trigtech_fft_columns!(_trigtech_inverse_column!, dest, c, :bwd, Complex{R}, Complex{R}, policy)
    symm && (dest .= real.(dest))
    return dest
end

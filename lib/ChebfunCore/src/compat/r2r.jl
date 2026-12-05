# Native layouts have packed columns and own their in-place buffer. FFTW
# records dimensions, strides, alignment and flags on the plan. Every cached
# plan uses dimension 1 and ESTIMATE. Julia workers use one-thread plans.
const _R2RNumber = Union{Float32,Float64,ComplexF32,ComplexF64}
struct _R2RWorkspace{T,P}
    plan::P
    input::Matrix{T}
end
_fft_workspace_bytes(work::_R2RWorkspace) = sizeof(work.input)

const _R2RKey = Tuple{DataType,Int32,Int,Int,Int,Int}
@static if VERSION >= v"1.12"
    const _r2r_workspace_cache = Base.OncePerProcess(_FFTWorkspaceCache{_R2RKey,_R2RWorkspace})
else
    _r2r_workspace_cache() = nothing
end

# MKL's FFTW interface does not implement all the r2r plans we use.
_r2r_provider_supported(provider=FFTW.fftw_provider) = provider == "fftw"

struct _R2RAdapter{R}
    scale::R
    first_input::R
    first_output::R
    last_input::R
    last_output::R
    reverse_input::Bool
    reverse_output::Bool
    parity::Symbol
end

function _r2r_lease(cache, kind, ::Type{T}, n, m, slot, points) where {T}
    work, key = _fft_lease(cache, (T, Int32(kind), n, m, slot), points) do num_threads
        buf = Matrix{T}(undef, n, m)
        _R2RWorkspace(FFTW.plan_r2r!(buf, kind, (1,); flags=FFTW.ESTIMATE, num_threads), buf)
    end
    return work::Union{Nothing,_R2RWorkspace{T}}, key
end

function _r2r_cleanup!(out, u, col, parity, n)
    if parity === :coefficients
        even = odd = true
        @inbounds for i in 1:cld(n, 2)
            a, b = u[i, col], u[n-i+1, col]
            even &= a == b && isfinite(a)
            odd &= a == -b && isfinite(a)
        end
        if even
            @inbounds for i in 2:2:n
                out[i, col] = 0
            end
        end
        if odd
            @inbounds for i in 1:2:n
                out[i, col] = 0
            end
        end
    elseif parity === :values
        even = all(iszero, view(u, 2:2:n, col))
        odd = all(iszero, view(u, 1:2:n, col))
        if even || odd
            @inbounds for i in 1:cld(n, 2)
                j = n-i+1
                a, b = out[i, col], out[j, col]
                v = even ? (a + b) / 2 : (a - b) / 2
                out[i, col] = v
                out[j, col] = even || i == j ? v : -v
            end
        end
    end
    return
end

function _r2r_apply!(out, work::_R2RWorkspace, u, cols, spec::_R2RAdapter)
    buf = work.input
    n = size(buf, 1)
    @inbounds for (k, col) in enumerate(cols)
        @simd for i in 1:n
            buf[i, k] = u[spec.reverse_input ? n-i+1 : i, col]
        end
        buf[1, k] *= spec.first_input
        isone(spec.last_input) || (buf[n, k] *= spec.last_input)
    end
    mul!(buf, work.plan, buf)
    @inbounds for (k, col) in enumerate(cols)
        @simd for i in 1:n
            out[i, col] = spec.scale * buf[spec.reverse_output ? n-i+1 : i, k]
        end
        out[1, col] *= spec.first_output
        isone(spec.last_output) || (out[n, col] *= spec.last_output)
        _r2r_cleanup!(out, u, col, spec.parity, n)
    end
    return out
end

function _r2r_apply_chunks!(out, u::AbstractMatrix{T}, kind, spec, nchunks, cache) where {T}
    n, m = size(u)
    ranges = [(fld((i-1)*m, nchunks)+1):fld(i*m, nchunks) for i in 1:nchunks]
    workspaces = _R2RWorkspace{T}[]
    try
        for (slot, cols) in enumerate(ranges)
            work, _ = _r2r_lease(cache, kind, T, n, length(cols), slot, 0)
            work === nothing && return nothing
            push!(workspaces, work)
        end
        @sync for (cols, work) in zip(ranges, workspaces)
            Threads.@spawn _r2r_apply!(out, work, u, cols, spec)
        end
        return out
    finally
        for (slot, (cols, work)) in enumerate(zip(ranges, workspaces))
            _fft_return(cache, (T, Int32(kind), n, length(cols), slot, 1), work)
        end
    end
end

function _r2r_transform(u::AbstractMatrix{T}, kind, scale;
                        first_input=1, first_output=1, last_input=1, last_output=1,
                        reverse_input=false, reverse_output=false, parity=:none,
                        chunking::Bool=true,
                        threading::Bool=_THREADING_ENABLED[]) where {T<:_R2RNumber}
    Base.require_one_based_indexing(u)
    _r2r_provider_supported() && !_fft_matlab_batching() || return nothing
    n, m = size(u)
    isempty(u) && return Matrix(u)
    R = real(T)
    # The unnormalized transform and endpoint doubling need headroom.
    # Preserve the port's nonfinite and overflow behavior outside it.
    limit = floatmax(R) / (4n)
    all(x -> abs(real(x)) <= limit && abs(imag(x)) <= limit, u) || return nothing
    spec = _R2RAdapter(R(scale), R(first_input), R(first_output), R(last_input), R(last_output),
                       reverse_input, reverse_output, parity)
    cache = _r2r_workspace_cache()
    nchunks = min(Threads.nthreads(:default), m, length(u) ÷ (1 << 15))
    if threading && chunking && nchunks > 1 && n >= 4096 && length(u) >= (1 << 17)
        result = _r2r_apply_chunks!(Matrix{T}(undef, n, m), u, kind, spec, nchunks, cache)
        result === nothing || return result
    end

    work, key = _r2r_lease(cache, kind, T, n, m, 0, threading ? length(u) : 0)
    work === nothing && return nothing
    try
        return _r2r_apply!(Matrix{T}(undef, n, m), work, u, 1:m, spec)
    finally
        _fft_return(cache, key, work)
    end
end
_r2r_transform(u, kind, scale; kwargs...) = nothing

const _BASIS_FASTTRANSFORMS = Base.PkgId(Base.UUID("057dd010-8810-581a-b7be-e3fc3b93f78c"),
                                        "FastTransforms")
const _basis_backend = Ref{Module}()
const _basis_threads = Ref(1)

function _basis_init()
    if _fft_matlab_batching()
        # System FFTW 3.3.8 provides threading symbols in a separate
        # library. FastTransforms links the base library and needs those
        # symbols visible when its initializer runs.
        lib = Libdl.dlopen(FFTW.libfftw3_no_init)
        Libdl.dlopen(Libdl.dlpath(lib),
                          Libdl.RTLD_LAZY | Libdl.RTLD_GLOBAL)
        Libdl.dlclose(lib)
    end
    # Downstream package images should not serialize a dynamic dependency
    # load. The extension compiles its own workloads after importing it.
    Base.generating_output() && return
    # A top-level import would initialize FastTransforms before this
    # initializer. Load the required dependency here so FFTW can be sampled
    # immediately before FastTransforms initializes in this process.
    # Hold FFTW 1.10's planner lock across the snapshot, the dependency's
    # native initializer and restoration. Another task's scoped thread
    # count must expire before we take the snapshot.
    lock(FFTW.fftwlock) do
        was_loaded = Base.root_module_exists(_BASIS_FASTTRANSFORMS)
        # Load by the declared identity so downstream precompilation does
        # not record FastTransforms as a dependency of its top-level module.
        load_backend = () -> Base.require(_BASIS_FASTTRANSFORMS)
        if was_loaded
            _basis_backend[] = load_backend()
        else
            _basis_backend[] = _fft_preserve_single_threads() do
                if _fft_has_thread_query(Float64)
                    saved = _fft_planner_threads(Float64)
                    try
                        load_backend()
                    finally
                        if _fft_planner_threads(Float64) != saved
                            _fft_set_planner_threads(Float64, saved)
                        end
                    end
                else
                    # FFTW 3.3.8 has no query. Restore the fresh-load count
                    # for the single-threaded comparison backend.
                    backend = load_backend()
                    Base.invokelatest() do
                        backend.ft_fftw_plan_with_nthreads(1)
                    end
                    backend
                end
            end
        end
    end

    omp = first(split(get(ENV, "OMP_NUM_THREADS", "1"), ','; limit=2))
    setting = get(ENV, "CHEBFUN_FASTTRANSFORMS_THREADS", omp)
    requested = tryparse(Cint, strip(setting))
    _basis_threads[] = requested === nothing ? 1 : max(1, Int(requested))
    Base.invokelatest() do
        _basis_backend[].ft_set_num_threads(_basis_threads[])
    end
    return
end

struct _BasisWorkspace{P}
    plan::P
    bytes::Int
end
_fft_workspace_bytes(work::_BasisWorkspace) = work.bytes

# Keys include parameter precision and MPFR context. Cache only a bounded
# number of native handles, budgeting for a dense triangular plan and scratch.
@static if VERSION >= v"1.12"
    const _basis_workspace_cache = Base.OncePerProcess(_FFTWorkspaceCache{Tuple,_BasisWorkspace})
else
    _basis_workspace_cache() = nothing
end

_basis_realtype(::Type{T}) where {T} = real(float(T))

function _basis_convert(kind::Symbol, C::AbstractMatrix{T}, parameters...;
                        normleg::Bool=false, trans::Bool=false) where {T}
    Base.require_one_based_indexing(C)
    isassigned(_basis_backend) || return nothing
    isconcretetype(T) && T <: Number || return nothing
    R = promote_type(_basis_realtype(T), map(typeof, parameters)...)
    R <: Union{Float32,Float64,BigFloat} || return nothing
    # Preserve the port's propagation of NaNs and infinities.
    all(isfinite, C) || return nothing
    return _basis_convert(R, kind, C, parameters, normleg, trans)
end

function _basis_convert(::Type{R}, kind::Symbol, C, parameters, normleg, trans) where {R}
    n, m = size(C)
    m == 0 && return Matrix(C)
    params = map(R, parameters)
    bits = precision(R)
    mode = R === BigFloat ? rounding(BigFloat) : RoundNearest
    normalized = normleg && !(kind === :leg2cheb && trans)
    key = (kind, n, params, normalized, trans, bits, mode, R)
    backend = _basis_backend[]
    cache = _basis_workspace_cache()
    work = _fft_take(cache, key)
    # OpenMP's thread limit belongs to the calling native thread. These
    # conversions execute outside Julia chunk workers.
    backend.ft_set_num_threads(_basis_threads[])
    if work === nothing
        makeplan = getproperty(backend, Symbol(:plan_, kind))
        plan = if kind === :leg2cheb || kind === :cheb2leg
            makeplan(R, n; normleg=normalized)
        else
            makeplan(R, n, params...)
        end
        plan = trans ? transpose(plan) : plan
        bytes_per_entry = R === BigFloat ? cld(bits, 8) + 32 : sizeof(R)
        bytes = Int(min(typemax(Int), widemul(n, n) * bytes_per_entry))
        work = _BasisWorkspace(plan, bytes)
    end

    try
        return _basis_apply(R, work, C, normleg && !normalized, bits)
    finally
        _fft_return(cache, key, work; limit=512 << 20, entries=16)
    end
end

_basis_pack(::Type{R}, x, bits) where {R} = convert(R, x)
_basis_pack(::Type{BigFloat}, x, bits) = BigFloat(x; precision=bits)

function _basis_apply(::Type{R}, work::_BasisWorkspace, C, prescale, bits) where {R}
    iscomplex = eltype(C) <: Complex
    # Pack both components as columns for the same real basis matrix.
    n, m = size(C)
    buf = Matrix{R}(undef, n, iscomplex ? 2m : m)
    @inbounds for j in 1:m, i in 1:n
        buf[i, j] = _basis_pack(R, real(C[i, j]), bits)
        if iscomplex
            buf[i, j+m] = _basis_pack(R, imag(C[i, j]), bits)
        end
    end
    if prescale
        # The port scales Legendre coefficients before the transposed
        # conversion, so the diagonal is still on the input side.
        buf .*= sqrt.(R.(0:n-1) .+ R(0.5))
    end
    lmul!(work.plan, buf)
    iscomplex || return buf
    return complex.(view(buf, :, 1:m), view(buf, :, m+1:2m))
end

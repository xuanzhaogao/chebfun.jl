@testset "parallel series kernels" begin
    serial = ExecutionOptions(threading=:serial)
    fftw_threads = FFTW.version >= v"3.3.9" ? FFTW.get_num_threads() : nothing
    blas_threads = BLAS.get_num_threads()

    n = 16385
    x = chebpts(ChebTech2, n)
    u = [cos(j * acos(t)) for t in x, j in 1:16]
    f = from_values(Chebyshev2, u; execution=serial)
    @test from_values(Chebyshev2, u) == f
    @test samplevalues(f) == samplevalues(f; execution=serial)
    @test maximum(abs, samplevalues(f) - u) <= 16eps()

    c = [sin(k+j)/(1+80-k) for k in 1:80, j in 1:4]
    rootsfit = from_coefficients(Chebyshev2, c)
    r = roots(rootsfit; execution=serial)
    @test roots(rootsfit) == r

    c = zeros(ComplexF64, 65, 4)
    for j in 1:4
        c[33-(4+j), j] = c[33+(4+j), j] = 0.5
    end
    f = from_coefficients(FourierSeries, c; real_output=Val(true))
    rr = roots(f; execution=serial)
    @test roots(f) == rr
    x = collect(range(-0.999, 0.999; length=16384))
    legacy = TrigTech(f)
    y = legacy(x)
    previous = set_threading!(false)
    try
        @test legacy(x) == y
        @test from_values(Chebyshev2, u) == from_values(Chebyshev2, u; execution=serial)
        @test roots(rootsfit) == r
        @test roots(f) == rr
    finally
        set_threading!(previous)
    end
    fftw_threads === nothing || @test FFTW.get_num_threads() == fftw_threads
    @test BLAS.get_num_threads() == blas_threads
end

@testset "Large Chebyshev plans respect the execution policy" begin
    C = ChebfunCore
    if VERSION >= v"1.12" && C._fft_has_thread_query()
        serial = ExecutionOptions(threading=:serial)
        fftw_threads = FFTW.get_num_threads()
        FFTW.set_num_threads(8) do
            n = 65_539
            fft_length = 2(n - 1)
            values = [sinpi(3j / n) + cospi(2j / n) for j in 1:n]
            cache = C._fft_workspace_cache()
            for kind in (:c2r, :r2c), count in (1, 8)
                C._fft_take(cache, (kind, fft_length, count))
            end
            f = @inferred from_values(Chebyshev2, values; execution=serial)
            reconstructed = @inferred samplevalues(f; execution=serial)
            for kind in (:c2r, :r2c)
                @test haskey(cache.idle, (kind, fft_length, 1))
                @test !haskey(cache.idle, (kind, fft_length, 8))
            end
            @test maximum(abs, reconstructed - values) <= 16eps()
            automatic = @inferred from_values(Chebyshev2, values)
            @test maximum(abs, samplevalues(automatic) - values) <= 16eps()
            for kind in (:c2r, :r2c)
                @test haskey(cache.idle, (kind, fft_length, 8))
            end
            @test FFTW.get_num_threads() == 8

            if C._r2r_provider_supported()
                n = 1 << 17
                values = sinpi.((0:n-1) ./ (n ÷ 2))
                cache = C._r2r_workspace_cache()
                for kind in (FFTW.REDFT10, FFTW.REDFT01), count in (1, 8)
                    C._fft_take(cache, (Float64, Int32(kind), n, 1, 0, count))
                end
                f = @inferred from_values(Chebyshev1, values; execution=serial)
                reconstructed = @inferred samplevalues(f; execution=serial)
                for kind in (FFTW.REDFT10, FFTW.REDFT01)
                    @test haskey(cache.idle, (Float64, Int32(kind), n, 1, 0, 1))
                    @test !haskey(cache.idle, (Float64, Int32(kind), n, 1, 0, 8))
                end
                automatic = @inferred from_values(Chebyshev1, values)
                @test maximum(abs, samplevalues(automatic) - reconstructed) <= 16eps()
                for kind in (FFTW.REDFT10, FFTW.REDFT01)
                    @test haskey(cache.idle, (Float64, Int32(kind), n, 1, 0, 8))
                end
                @test FFTW.get_num_threads() == 8
            end
        end
        @test FFTW.get_num_threads() == fftw_threads
    end
end

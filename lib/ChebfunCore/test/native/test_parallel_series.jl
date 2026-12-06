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

@testset "Serial Chebyshev multiplication and quadrature FFTs" begin
    core = ChebfunCore
    if VERSION >= v"1.12" && core._fft_has_thread_query()
        n = 32_771
        c = zeros(n)
        c[end] = 1
        serial = ExecutionOptions(threading=:serial)
        f = from_coefficients(Chebyshev2, c; vscale=1.0, ishappy=false, execution=serial)
        g = from_coefficients(Chebyshev2, 0.5 .* c; vscale=0.5, ishappy=false, execution=serial)
        cache = core._fft_workspace_cache()
        product_length = 4n - 3
        weight_length = 1 << 17
        product_plans = ((Float64, :r2c, product_length), (Float64, :c2r, product_length))
        weight_plan = (Float64, :bwd, weight_length)
        previous = set_threading!(false)
        try
            FFTW.set_num_threads(8) do
                for plan in (product_plans..., weight_plan), count in (1, 8)
                    core._fft_take(cache, (plan..., count))
                end
                product = @inferred f .* g
                x = [-0.5, 0.0, 0.5]
                @test maximum(abs, product(x) - f(x) .* g(x)) <= 25eps()
                for plan in product_plans
                    @test (plan..., 1) in keys(cache.idle)
                    @test (plan..., 8) ∉ keys(cache.idle)
                end
                @test FFTW.get_num_threads() == 8

                x, w = chebpts(weight_length + 1; nargout=2)
                @test length(x) == length(w) == weight_length + 1
                @test abs(sum(w) - 2) <= 4eps()
                @test (weight_plan..., 1) in keys(cache.idle)
                @test (weight_plan..., 8) ∉ keys(cache.idle)
                @test FFTW.get_num_threads() == 8
            end
        finally
            set_threading!(previous)
        end
    end
end

@testset "Legacy ChebTech2 fit uses one batch with eight FFTW threads" begin
    core = ChebfunCore
    if VERSION >= v"1.12" && core._fft_has_thread_query() && core._r2r_provider_supported()
        n, m = 32_769, 4
        op = VecOp(x -> hcat((sinpi.(k .* x) for k in 1:m)...))
        pref = MStruct(minSamples=n, maxLength=n, sampleTest=false)
        cache = core._r2r_workspace_cache()
        plan = (Float64, Int32(FFTW.REDFT00), n, m, 0)
        FFTW.set_num_threads(8) do
            for count in (1, 8)
                core._fft_take(cache, (plan..., count))
            end
            f = chebtech2(op, nothing, pref)
            x = [-0.73, -0.17, 0.29, 0.63]
            @test f.ishappy
            @test maximum(abs, f(x) - op(x)) <= 16eps()
            @test (plan..., 8) in keys(cache.idle)
            @test (plan..., 1) ∉ keys(cache.idle)
            @test FFTW.get_num_threads() == 8
        end
    end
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
                C._fft_take(cache, (Float64, kind, fft_length, count))
            end
            f = @inferred from_values(Chebyshev2, values; execution=serial)
            reconstructed = @inferred samplevalues(f; execution=serial)
            for kind in (:c2r, :r2c)
                @test haskey(cache.idle, (Float64, kind, fft_length, 1))
                @test !haskey(cache.idle, (Float64, kind, fft_length, 8))
            end
            @test maximum(abs, reconstructed - values) <= 16eps()
            automatic = @inferred from_values(Chebyshev2, values)
            @test maximum(abs, samplevalues(automatic) - values) <= 16eps()
            for kind in (:c2r, :r2c)
                @test haskey(cache.idle, (Float64, kind, fft_length, 8))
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

@testset "Chebyshev sampling preserves the execution policy at entry" begin
    C = ChebfunCore
    if VERSION >= v"1.12" && C._fft_has_thread_query()
        n = 65_537
        len = 2(n - 1)
        options = ApproximationOptions(Chebyshev2; fixed_length=n)
        cache = C._fft_workspace_cache()
        saved = set_threading!(true)
        try
            FFTW.set_num_threads(8) do
                for (initial, callback, execution, selected) in (
                    (true, false, ExecutionOptions(), 8),
                    (false, true, ExecutionOptions(), 1),
                    (true, true, ExecutionOptions(threading=:serial), 1),
                )
                    set_threading!(initial)
                    for count in (1, 8)
                        C._fft_take(cache, (Float64, :bwd, len, count))
                    end
                    op = VecOp(x -> begin
                        set_threading!(callback)
                        cospi.(x)
                    end)
                    f = approximate(Chebyshev2, op; options, execution, value_type=Float64)
                    @test abs(f(0.3) - cospi(0.3)) <= 5eps()
                    @test haskey(cache.idle, (Float64, :bwd, len, selected))
                    @test !haskey(cache.idle, (Float64, :bwd, len, 9 - selected))
                    @test FFTW.get_num_threads() == 8
                end
            end
        finally
            set_threading!(saved)
        end
    end
end

@testset "Legacy ChebTech2 quotient uses one execution policy" begin
    C = ChebfunCore
    if VERSION >= v"1.12" && C._fft_has_thread_query()
        n = 65_537
        len = 2(n - 1)
        c = zeros(n)
        c[1:2] .= (2.0, 0.5)
        denominator = ChebTech2(c)
        cache = C._fft_workspace_cache()
        saved = set_threading!(true)
        try
            FFTW.set_num_threads(8) do
                for (threading, selected) in ((true, 8), (false, 1))
                    set_threading!(threading)
                    for kind in (:r2c, :bwd), count in (1, 8)
                        C._fft_take(cache, (Float64, kind, len, count))
                    end
                    q = rdivide(1.0, denominator)
                    @test q.ishappy
                    @test abs(q(0.3) - inv(2 + 0.5 * 0.3)) <= 5eps()
                    for kind in (:r2c, :bwd)
                        @test haskey(cache.idle, (Float64, kind, len, selected))
                        @test !haskey(cache.idle, (Float64, kind, len, 9 - selected))
                    end
                    @test FFTW.get_num_threads() == 8
                end

                if C._r2r_provider_supported()
                    set_threading!(true)
                    n, m = 32_769, 4
                    c = zeros(n, m)
                    c[1, :] .= 2
                    c[2, :] .= (1:m) ./ 8
                    cache = C._r2r_workspace_cache()
                    key = (Float64, Int32(FFTW.REDFT00), n, m, 0)
                    for count in (1, 8)
                        C._fft_take(cache, (key..., count))
                    end
                    for slot in 1:m
                        C._fft_take(cache, (Float64, Int32(FFTW.REDFT00), n, 1, slot, 1))
                    end
                    q = rdivide(1.0, ChebTech2(c))
                    @test q.ishappy
                    @test maximum(abs, vec(q(0.3)) .- inv.(2 .+ (1:m) .* (0.3 / 8))) <= 5eps()
                    @test haskey(cache.idle, (key..., 8))
                    @test !haskey(cache.idle, (key..., 1))
                    @test all(key -> key[3] != n || key[5] == 0, keys(cache.idle))
                    @test FFTW.get_num_threads() == 8
                end
            end
        finally
            set_threading!(saved)
        end
    end
end

@testset "Concurrent cold transforms prepare plans before spawning workers" begin
    if Threads.nthreads(:default) >= 8
        for iteration in 1:3
            tasks = map(1:8) do slot
                Threads.@spawn begin
                    n = 16384 + 8iteration + slot
                    T = isodd(slot) ? Float32 : Float64
                    x = T[sin(i/13 + j) for i in 1:n, j in 1:16]
                    cheb = from_values(Chebyshev1, x)
                    fourier = from_values(FourierSeries, x)
                    all(isfinite, samplevalues(cheb)) && all(isfinite, samplevalues(fourier))
                end
            end
            status = timedwait(() -> all(istaskdone, tasks), 90; pollint=0.01)
            @test status === :ok
            status === :ok || break
            @test all(fetch, tasks)
        end

        # A caller that owns the FFTW lock can prepare plans reentrantly.
        # Its chunk workers must only execute the already prepared plans.
        task = Threads.@spawn lock(FFTW.fftwlock) do
            x = [sin(i/13 + j) for i in 1:16397, j in 1:16]
            cheb = from_values(Chebyshev1, x)
            fourier = from_values(FourierSeries, x)
            return all(isfinite, samplevalues(cheb)) && all(isfinite, samplevalues(fourier))
        end
        status = timedwait(() -> istaskdone(task), 90; pollint=0.01)
        @test status === :ok
        status === :ok && @test fetch(task)
    end
end

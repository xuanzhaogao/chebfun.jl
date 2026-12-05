@testset "native Fourier series" begin
    for R in (Float32, Float64)
        for n in (1, 2, 17, 32, 65)
            x = R.(trigpts(TrigTech, n))
            y = cospi.(x)
            f = @inferred from_values(FourierSeries, y)
            @test @inferred(coefficients(f)) isa Vector{Complex{R}}
            @test eltype(f) === R
            @test ncoefficients(f) == n
            @test ncomponents(f) == 1
            @test ishappy(f)
            @test maximum(abs, @inferred(samplevalues(f)) - y) <= 8eps(R)
            @test maximum(abs, @inferred(f(x)) - y) <= 8eps(R)
        end
        x = R.(trigpts(TrigTech, 32))
        v = [cospi.(x) cispi.(x) 2sinpi.(x)]
        f = @inferred from_values(FourierSeries, v)
        @test samplevalues(f) isa Matrix{Complex{R}}
        @test all(isreal, f(x)[:, [1, 3]])
        @test f(x) ≈ v
        z = complex(R(0.25), R(0.125))
        @test @inferred(f(z)) ≈ [cospi(z), exp(im * R(pi) * z), 2sinpi(z)]
        @test @inferred(f(R(0.25))) isa Vector{Complex{R}}
        @test @inferred(f(Float64[0.25])) isa Matrix{ComplexF64}
        @test @inferred(f(R[0.25])) isa Matrix{Complex{R}}
        dest = similar(v)
        @test @inferred(evaluate!(dest, f, x)) === dest
        @test dest == f(x)
        @test_throws DimensionMismatch evaluate!(vec(dest), f, x)
        @test_throws ArgumentError evaluate!(zeros(R, size(v)), f, x)
        @test_throws ArgumentError evaluate!(f.coeffs, f, x)
        @test !isreal(f)
        onecol = @inferred from_values(FourierSeries, reshape(real.(v[:, 1]), :, 1))
        @test @inferred(onecol(R(0.125))) isa Vector{R}
        @test @inferred(onecol(x)) isa Matrix{R}
        @test @inferred(sum(onecol)) isa Vector{R}
        @test @inferred(vscale(onecol)) isa Vector{R}

        for a in (one(R), complex(one(R), R(2)))
            f = @inferred from_coefficients(FourierSeries, [a, zero(a)];
                                             real_output=Val(a isa Real))
            x = R[1/4, 1/2]
            d1 = @inferred diff(f)
            d2 = @inferred diff(f, 2)
            d3 = @inferred diff(f, 3)
            @test length(d1) == length(d3) == 3
            @test length(d2) == 2
            @test d1(x) ≈ -a * R(pi) .* sinpi.(x) rtol=8eps(R)
            @test d2(x) ≈ -a * R(pi)^2 .* cospi.(x) rtol=8eps(R)
            @test d3(x) ≈ a * R(pi)^3 .* sinpi.(x) rtol=8eps(R)
            p = @inferred cumsum(f)
            @test iszero(p(-1))
            @test iszero(first(samplevalues(p)))
            @test length(p) == 3
            @test diff(p)(x) ≈ f(x)
            @test diff(f, 0) === f
            @test @inferred(sum(f)) == zero(a)
            @test @inferred(norm(f, 2)) ≈ abs(a)
            @test @inferred(roots(f)) ≈ [-0.5, 0.5]
        end

        f = from_coefficients(FourierSeries, R[1, 10eps(R)]; real_output=true, vscale=one(R))
        @test iszero(cumsum(f)(-1))
        g = from_coefficients(FourierSeries, R[1, 11eps(R)]; real_output=true, vscale=one(R))
        @test_throws DomainError cumsum(g)
        @test collect(@inferred(extrema(f))) ≈ [-1.0, 1.0] rtol=32eps(R)
        @test first(findmax(f)) ≈ 1.0 rtol=32eps(R)
        @test first(findmin(f)) ≈ -1.0 rtol=32eps(R)
        @test roots(from_coefficients(FourierSeries, R[0])) == [0.0]
        @test isempty(roots(from_coefficients(FourierSeries, R[1])))
        @test_throws DomainError extrema(from_coefficients(FourierSeries, Complex{R}[im]))

        x = R[-0.75, 0, 0.25, 0.5]
        f = from_coefficients(FourierSeries, R[1, 0]; real_output=Val(true))
        g = from_coefficients(FourierSeries, Complex{R}[0, 2, 1])
        @test (@inferred(f + g))(x) ≈ f(x) + g(x)
        @test (@inferred(f - g))(x) ≈ f(x) - g(x)
        @test (@inferred(3f))(x) ≈ 3f(x)
        @test (@inferred(f / 3))(x) ≈ f(x) / 3
        @test (@inferred(f .* g))(x) ≈ f(x) .* g(x)
        @test (@inferred(f ./ g))(x) ≈ f(x) ./ g(x) atol=16eps(R)
        @test (f .+ R(1))(x) ≈ f(x) .+ 1
        @test (R(1) ./ g)(x) ≈ 1 ./ g(x)
        @test resize_series(f, 5)(x) ≈ f(x)
    end

    f = from_coefficients(FourierSeries, ComplexF32[1+2im, 0]; real_output=false)
    setprecision(192) do
        z = BigFloat(1)/4 + im * BigFloat(1)/8
        @test @inferred(f(z)) isa Complex{BigFloat}
        @test abs(f(z) - (1+2im)*cospi(z)) <= 16eps(BigFloat)
    end

    # Check the blocked recurrence and precision promotion pointwise.
    for R in (Float32, Float64), n in (128, 129)
        x = R.(range(-0.999, 0.999, length=259))
        modes = (1 - (n ÷ 2 + 1)):((n - 1) ÷ 2)
        c = Complex{R}[complex(cos(k), sin(k)) / (1 + abs(k))^2 for k in modes]
        f = from_coefficients(FourierSeries, c)
        y = evaluate!(similar(x, Complex{R}), f, x; workspace=FourierWorkspace(R))
        setprecision(192) do
            for i in (1, 2, 90, 130, 194, 258, 259)
                t = BigFloat(x[i])
                ref = zero(Complex{BigFloat})
                for (j, k) in enumerate(modes)
                    phase = iseven(n) && j == 1 ? cospi(k * t) : cispi(k * t)
                    ref += c[j] * phase
                end
                @test abs(y[i] - ref) <= 48eps(R)
                @test abs(f(t) - ref) <= 128eps(BigFloat)
            end
        end
    end

    for R in (Float32, Float64)
        constant = from_coefficients(FourierSeries, R[1]; real_output=Val(true))
        padded = resize_series(constant, 4097)
        x = collect(range(R(-0.998), R(0.995); length=257))
        @test padded(x) == fill(one(R), length(x))
    end

    # One-column components and mixed reality survive metadata and
    # compatibility conversions without exposing storage through accessors.
    c = [1.0 + 0im 1+2im; 0 0]
    f = from_coefficients(FourierSeries, c; real_output=[true, false], vscale=[1, sqrt(5)])
    c .= 0
    coefficients(f) .= 0
    vscale(f) .= 0
    @test f(0) == [1, 1+2im]
    @test vscale(f) == [1, sqrt(5)]
    @test FourierSeries(TrigTech(f)) == f
    nodes = trigpts(TrigTech, 17)
    single = from_values(FourierSeries, Float32.(sinpi.(nodes) .+ cospi.(2nodes)))
    widened = TrigTech(single)
    @test widened.values == ChebfunCore.coeffs2vals(TrigTech, widened.coeffs)
    @test maximum(abs, vec(widened.values) - widened(nodes)) <= 8eps()
    @test (@inferred(cumsum(f)))(-1) == zeros(ComplexF64, 2)
    @test all(r -> r ≈ [-0.5, 0.5], @inferred(roots(f)))
    rf = from_coefficients(FourierSeries, Float64[1, 0]; real_output=Val(true))
    dest = Ref{Float64}()
    @test @inferred(evaluate!(dest, rf, 0)) === dest
    @test dest[] == 1.0
    @test @inferred(chop_index(resize_series(rf, 65))) == 3
    @test_throws DimensionMismatch chop_index(rf; workspace=zeros(2))
    empty_components = from_values(FourierSeries, zeros(ComplexF64, 0, 0))
    for result in (empty_components + f, f - empty_components,
                   empty_components .* f, f ./ empty_components)
        @test size(coefficients(result)) == (0, 2)
        @test !ishappy(result)
    end

    state = FFTW.version >= v"3.3.9" ? FFTW.get_num_threads() : nothing
    blas = BLAS.get_num_threads()
    opts = ExecutionOptions(threading=:serial)
    vals = [sinpi(k*j/8192) for k in 0:16383, j in 1:16]
    f = from_values(FourierSeries, vals)
    fs = from_values(FourierSeries, vals; execution=opts)
    @test f == fs
    @test samplevalues(f) == samplevalues(f; execution=opts)
    x = collect(range(-0.999, 0.999, length=16384))
    b = from_coefficients(FourierSeries, ComplexF64[1/(1+abs(k))^2 for k in -128:128])
    ref = evaluate!(similar(x, ComplexF64), b, x; execution=opts)
    @test b(x) == ref
    saved = set_threading!(false)
    try
        @test b(x) == ref
        @test from_values(FourierSeries, vals) == fs
    finally
        set_threading!(saved)
    end
    if Threads.nthreads() > 1 && state !== nothing
        tasks = [Threads.@spawn(from_values(FourierSeries, vals)) for _ in 1:3]
        @test all(g -> maximum(abs, coefficients(g) - coefficients(fs)) <= 16eps(), fetch.(tasks))
        task = FFTW.set_num_threads(3) do
            child = Threads.@spawn from_values(FourierSeries, cospi.(trigpts(TrigTech, 1031)))
            @test timedwait(() -> istaskdone(child), 10; pollint=0.01) === :ok
            @test FFTW.get_num_threads() == 3
            child
        end
        cold = fetch(task)
        @test maximum(abs, samplevalues(cold) - cospi.(trigpts(TrigTech, 1031))) <= 20eps()
    end
    state === nothing || @test FFTW.get_num_threads() == state
    @test BLAS.get_num_threads() == blas
end

@testset "Large Fourier plans respect the execution policy" begin
    C = ChebfunCore
    if VERSION >= v"1.12" && C._fft_has_thread_query()
        n = 1 << 17
        values = sinpi.((0:n-1) ./ (n ÷ 2))
        cache = C._trigtech_fft_cache()
        threaded_key = (Float64, :r2c, n, 0, 8)
        FFTW.set_num_threads(8) do
            C._fft_take(cache, threaded_key)
            serial = @inferred from_values(FourierSeries, values; execution=ExecutionOptions(threading=:serial))
            @test haskey(cache.idle, (Float64, :r2c, n, 0, 1))
            @test !haskey(cache.idle, threaded_key)
            automatic = @inferred from_values(FourierSeries, values)
            @test haskey(cache.idle, threaded_key)
            @test maximum(abs, coefficients(automatic) - coefficients(serial)) <= 16eps()
            if Threads.nthreads(:default) > 1
                # Two columns at the FFTW crossover take two Julia chunks.
                for slot in 1:2, count in (1, 8)
                    C._fft_take(cache, (Float64, :r2c, n, slot, count))
                end
                @inferred from_values(FourierSeries, hcat(values, values))
                for slot in 1:2
                    @test haskey(cache.idle, (Float64, :r2c, n, slot, 1))
                    @test !haskey(cache.idle, (Float64, :r2c, n, slot, 8))
                end
            end
            @test FFTW.get_num_threads() == 8
        end
    end
end

@testset "Fourier TrigTech conversions at real coordinates" begin
    scalar = from_coefficients(FourierSeries, ComplexF64[0, 0, 1]; real_output=Val(true))
    legacy = TrigTech(scalar)
    x = [0.0, 0.25, 0.5]
    @test legacy(0.0) == scalar(0.0) == 1.0
    @test legacy(x) ≈ scalar(x) atol=4eps()
    @test vec(legacy.coeffs) == [0.5, 0, 0.5]
    @test coefficients(scalar) == [0, 0, 1]

    c = ComplexF64[3im 3im; 0 0; 2im 2im; 2 2]
    mixed = from_coefficients(FourierSeries, c; real_output=[true, false])
    legacy = TrigTech(mixed)
    @test legacy.isReal == [true, false]
    @test legacy.coeffs[:, 1] == [0, 1, 0, 1]
    @test legacy.coeffs[:, 2] == c[:, 2]
    @test coefficients(mixed) == c
    @test isreal(first(legacy(0.0)))
    @test all(isreal, legacy.values[:, 1])
    @test legacy(x) ≈ mixed(x) atol=4eps()
    @test legacy.values ≈ samplevalues(mixed) atol=4eps()

    nyquist_derivative = diff(trigtech(ValsCoeffs(nothing, [1.0, 0.0])))
    projected = FourierSeries(nyquist_derivative)
    @test samplevalues(projected) == [0.0, 0.0]
    @test vscale(projected) == 0.0
    shifted = FourierSeries(nyquist_derivative + eps())
    @test samplevalues(shifted) == [eps(), eps()]
    @test vscale(shifted) == eps()
    @test_throws DomainError cumsum(shifted)
end

if FFTW.version == v"3.3.8"
    @testset "Grouped Fourier transforms under the FFTW planner lock" begin
        x = trigpts(TrigTech, 129)
        real_values = [cospi(j*t) for t in x, j in 1:4]
        mixed_values = complex.(real_values)
        mixed_values[:, 4] .= cispi.(4x)
        for values in (real_values, mixed_values)
            reference = from_values(FourierSeries, values)
            samples = samplevalues(reference)
            forward, inverse = lock(FFTW.fftwlock) do
                forward = @async from_values(FourierSeries, values)
                inverse = @async samplevalues(reference)
                @test timedwait(() -> istaskdone(forward) && istaskdone(inverse),
                                10; pollint=0.01) === :ok
                return forward, inverse
            end
            @test maximum(abs, coefficients(fetch(forward)) - coefficients(reference)) <= 8eps()
            @test maximum(abs, fetch(inverse) - samples) <= 32eps()
        end
    end
end

@testset "Fourier real-column projection" begin
    f = FourierSeries(diff(trigtech(ValsCoeffs(nothing, [1.0, 0.0]))))
    x = [0.25, 0.5]
    @test @inferred(norm(f)) == 0.0
    @test (@inferred(f + im))(x) == fill(im, length(x))
    @test (im - f)(x) == fill(im, length(x))
    @test (f * im)(x) == zeros(ComplexF64, length(x))
    @test (f / im)(x) == zeros(ComplexF64, length(x))
    @test @inferred(roots(f)) == [0.0]
    @test (f + 1)(0.25im) == f(0.25im) + 1

    # Projection must combine opposite modes as well as the mean and Nyquist.
    c = ComplexF64[3im, 0, 2im, 2]
    g = from_coefficients(FourierSeries, c; real_output=Val(true))
    expected_g = 2 .* cospi.(x)
    @test norm(g) ≈ 2.0
    @test (g + im)(x) ≈ expected_g .+ im
    @test (im * g)(x) ≈ im .* expected_g
    @test (g / im)(x) ≈ -im .* expected_g

    h = from_coefficients(FourierSeries, hcat(c, c); real_output=[true, false])
    added = @inferred(g + h)
    @test added(x) ≈ g(x) .+ h(x)
    @test added(0.25im)[1] ≈ 2g(0.25im)
    @test (h + im)(x) ≈ h(x) .+ im
    @test (im * h)(x) ≈ im .* h(x)
    @test norm(h) ≈ sqrt(29)

    columns = zeros(ComplexF64, 34, 4)
    columns[1, 1] = im
    columns[17:19, 2] = [-2, 1im, 2]
    columns[18, 3] = 1 + im
    columns[17:19, 4] = [0.5, 0, 0.5]
    r = from_coefficients(FourierSeries, columns; real_output=[true, true, true, false])
    opts = ExecutionOptions(threading=:serial)
    expected = [[0.0], [0.0], Float64[], [-0.5, 0.5]]
    @test all(isapprox.(@inferred(roots(r; execution=opts)), expected))
    @test all(isapprox.(@inferred(roots(r)), expected))
    single = from_coefficients(FourierSeries, ComplexF32.(columns);
                               real_output=[true, true, true, false])
    @test all(isapprox.(@inferred(roots(single)), expected))
    saved = set_threading!(false)
    try
        @test all(isapprox.(roots(r), expected))
    finally
        set_threading!(saved)
    end
end

@testset "Fourier exact-node evaluation" begin
    n = 4097
    for R in (Float32, Float64)
        x = ChebfunCore._trigtech_nodes(n, R)
        c = zeros(Complex{R}, n)
        c[end] = 1
        f = from_coefficients(FourierSeries, c)
        g = from_coefficients(FourierSeries, hcat(c, im .* c); real_output=[true, false])
        yf, yg = samplevalues(f), samplevalues(g)
        ix = [2, n, 71, 71]
        @test f(x) == yf
        @test g(x) == yg
        @test @inferred(f(x[71])) == yf[71]
        @test @inferred(g(x[71])) == yg[71, :]
        @test @inferred(f(x[ix])) == yf[ix]
        @test @inferred(g(x[ix])) == yg[ix, :]
        @test evaluate!(Ref{Complex{R}}(), f, x[71])[] == yf[71]
        @test evaluate!(similar(yg[71, :]), g, x[71]) == yg[71, :]
        @test evaluate!(similar(yf[ix]), f, x[ix]) == yf[ix]
        @test evaluate!(similar(yg[ix, :]), g, x[ix]) == yg[ix, :]

        off = R.(range(0.125, 0.25; length=64))
        mixed = [x[ix]; off]
        opts = ExecutionOptions(threading=:serial)
        for (s, y) in ((f, yf), (g, yg))
            result = s(mixed)
            @test selectdim(result, 1, 1:4) == selectdim(y, 1, ix)
            @test selectdim(result, 1, 5:length(mixed)) == s(off)
            dest = similar(result)
            @test evaluate!(dest, s, mixed; execution=opts) === dest
            @test dest == result
        end
        @test g(complex(x[71]))[1] ≈ cispi((n ÷ 2) * BigFloat(x[71])) atol=512eps(R)
        if R === Float32
            @test f(Float64(x[71])) isa ComplexF64
            @test f(Float64(x[71])) ≈ cispi((n ÷ 2) * Float64(x[71])) atol=512eps(Float64)
        elseif Threads.nthreads() > 1
            many_points = repeat(mixed, 128)
            reference = repeat(g(mixed), 128, 1)
            concurrent = Threads.@spawn g(many_points)
            dest = similar(reference)
            @test evaluate!(dest, g, many_points; workspace=FourierWorkspace(R), execution=opts) === dest
            @test dest == fetch(concurrent) == reference
        end
    end
end

@testset "MATLAB TrigTech Nyquist and primitive compatibility" begin
    x = [0.25, 0.5]
    for a in (1.0, 1.0 + 2im), k in 1:3
        f = trigtech(ValsCoeffs(nothing, [a, zero(a)]))
        df = diff(f, k)
        nyquist = a * (-im * pi)^k
        @test length(df) == 2
        @test df.isReal == f.isReal
        @test df.coeffs[1, 1] ≈ nyquist rtol=4eps()
        # R2025a keeps the negative Nyquist row and evaluates its cosine.
        expected = nyquist .* cos.(pi .* x)
        if a isa Real
            expected = real.(expected)
        end
        @test feval(df, x) ≈ expected rtol=8eps()
        a isa Real && k == 1 && @test df(0.5) == 0
    end
    f = trigtech(ValsCoeffs(nothing, [0.5im, 0, -0.5im]))
    first_primitive = cumsum(f)
    @test only(sum(first_primitive)) ≈ -2 / pi
    @test_throws ChebfunError("CHEBFUN:TRIGTECH:cumsum:meanNotZero",
        "Indefinite integrals are only possible for TRIGTECH objects with zero mean.") cumsum(first_primitive)
    @test cumsum(f, 2)(x) ≈ -sinpi.(x) ./ pi^2 rtol=8eps()
    @test abs(cumsum(f, 2)(-1)) <= eps()

    columns = trigtech(x -> (sinpi(x), cospi(x), sinpi(2x)))
    values, coeffs = copy(columns.values), copy(columns.coeffs)
    g = cumsum(columns, 2, 2)
    @test g.values == cumsum(cumsum(values; dims=2); dims=2)
    @test g.coeffs == cumsum(cumsum(coeffs; dims=2); dims=2)
    @test columns.values == values && columns.coeffs == coeffs
    @test g.isReal == columns.isReal
end

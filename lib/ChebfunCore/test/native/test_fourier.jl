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

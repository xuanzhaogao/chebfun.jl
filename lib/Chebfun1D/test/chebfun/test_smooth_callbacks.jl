using Test, Chebfun1D
using ChebfunCore: VecOp, Chebyshev2, ApproximationOptions, approximate

@testset "Smooth construction callbacks" begin
    domain = [-1, 1]
    f = @inferred chebfun(Float64, sin, domain)
    g = @inferred chebfun(ComplexF64, sin, domain)
    @test coefficients(f, 1) == real.(coefficients(g, 1))
    @test eltype(coefficients(g, 1)) === ComplexF64
    @test eltype(pointvalues(g)) === ComplexF64
    @test isreal(g)

    batch = VecOp(x -> hcat(x, sin.(x)))
    fixed = @inferred chebfun(ComplexF64, batch, [0, 1], 17)
    @test ncoefficients(fixed, 1) == 17
    @test eltype(coefficients(fixed, 1)) === ComplexF64
    @test isreal(fixed)

    complex_callback(a) = x -> complex(cos(4x), a*sin(4x))
    for a in (0.0, 1.0)
        g = @inferred chebfun(complex_callback(a), domain)
        @test eltype(coefficients(g, 1)) === ComplexF64
        @test isreal(g) == iszero(a)
    end

    # Only the later nested grid returns the wider type.
    wider(x) = x > 0.96 && x < 0.99 ? complex(sin(50x), 0.0) : sin(50x)
    f = chebfun(wider, domain)
    @test eltype(coefficients(f, 1)) === ComplexF64
    @test isreal(f)
    @test coefficients(f, 1) == coefficients(chebfun(ComplexF64, wider, domain), 1)
    @test_throws InexactError chebfun(Float64, wider, domain)

    late_piece(x) = x <= 0 ? sin(x) : complex(sin(x), x^3)
    pieces = chebfun(late_piece, [-1, 0, 1])
    @test eltype(coefficients(pieces, 1)) === ComplexF64
    @test eltype(coefficients(pieces, 2)) === ComplexF64
    @test pieces(0.23) ≈ late_piece(0.23) atol=1e-13

    op = VecOp(x -> length(x) == 17 ? sin.(50x) : hcat(sin.(50x), cos.(50x)))
    f = chebfun(op, domain, "resampling", "on")
    @test size(f, 2) == 2
    @test maximum(abs, vec(f(0.2)) .- [sin(10), cos(10)]) <= 1e-13
    @test_throws DimensionMismatch chebfun(Float64, op, domain, "resampling", "on")
    @test_throws DimensionMismatch approximate(Chebyshev2, op;
        options=ApproximationOptions(; refinement=:resampling))
end

@testset "Legacy resampling replays the observed shape" begin
    domain = [-1, 1]
    resampling = ("resampling", "on")
    shrinking = VecOp(x -> length(x) == 17 ? hcat(sin.(50x), cos.(50x)) : sin.(50x))
    f = chebfun(shrinking, domain, resampling...)
    @test size(f, 2) == 1
    @test length(f) == 90
    @test f(0.23) ≈ sin(50 * 0.23) atol=1e-13

    requests = Int[]
    irregular = VecOp(x -> begin
        push!(requests, length(x))
        length(x) == 17 && return sin.(50x)
        rows = length(x) == 33 ? 32 : length(x)
        return hcat(ones(rows), fill(2.0, rows))
    end)
    g = chebfun(irregular, domain, resampling...)
    @test filter(>=(17), requests) == [17, 33, 33]
    @test length(g) == 1
    @test g(0.23) == [1.0 2.0]
    @test_throws DimensionMismatch chebfun(Float64, irregular, domain, resampling...)
    @test_throws DimensionMismatch approximate(Chebyshev2, irregular;
        options=ApproximationOptions(; refinement=:resampling))
end

@testset "Typed compatibility fits validate all samples" begin
    domain = [-1, 1]
    interior(x) = abs(x) == 1 ? 0.0 : im*(1-x*x)
    accept = (args...) -> (true, 3)
    @test_throws InexactError chebfun(Float64, interior, domain, "vscale", [1.0 1.0])
    @test_throws InexactError chebfun(Float64, interior, domain, "happinessCheck", accept)

    later(x) = 0.99 < x < 1 ? complex(sin(50x), 0.0) : sin(50x)
    @test_throws InexactError chebfun(Float64, later, domain, "vscale", [1.0 1.0])
    independent(x) = x == -0.357998918959666 ? 1im : 0.0
    @test_throws InexactError chebfun(Float64, independent, domain, "happinessCheck", accept)

    wrong_rows = VecOp(x -> length(x) == 33 ? sin.(50x[1:end-1]) : sin.(50x))
    @test_throws DimensionMismatch chebfun(Float64, wrong_rows, domain,
        "happinessCheck", (args...) -> (false, 17), "resampling", "on")
end

@testset "Postprocessing preserves the selected storage type" begin
    domain = [-1, 1]
    truncated = chebfun(ComplexF64, sin, domain, "trunc", 5)
    @test length(truncated) == 5
    inferred = chebfun(x -> complex(sin(x), 0.0), domain, "trunc", 5)
    split = chebfun(ComplexF64, x -> abs(x-0.2), domain, "splitting", "on")
    @test length(breakpoints(split)) > 2
    for f in (truncated, inferred, split)
        @test eltype(pointvalues(f)) === ComplexF64
        @test all(k -> eltype(coefficients(f, k)) === ComplexF64, 1:length(breakpoints(f))-1)
        @test isreal(f)
    end
end

@testset "Strict chopping uses real ordering for real-valued coefficients" begin
    op(x) = (ComplexF64(1 + x), ComplexF64(1 - 2x))
    f = chebfun(op, [-1, 1], "happinessCheck", "strict", "sampleTest", false)
    @test length(f) == 2
    @test f(0.25) == [1.25 0.5]
    @test eltype(coefficients(f, 1)) === ComplexF64
end

@testset "First-kind fits preserve exact reality" begin
    real_fit = chebfun(exp, [-1, 1], 17, "chebkind", 1)
    complex_fit = chebfun(x -> ComplexF64(exp(x)), [-1, 1], 17, "chebkind", 1)
    @test isreal(complex_fit)
    @test coefficients(complex_fit, 1) == coefficients(real_fit, 1)
    @test eltype(coefficients(complex_fit, 1)) === ComplexF64
end

@testset "Typed pieces validate midpoint samples and share a width" begin
    tiny = [1.0, 1.0 + 2.0^-50]
    mid = sum(tiny) / 2
    op(x) = x == mid ? 1im : 0.0
    @test_throws InexactError chebfun(Float64, op, tiny)
    f = chebfun(op, tiny)
    @test coefficients(f, 1) == fill(1im, 1, 1)
    @test eltype(coefficients(f, 1)) === ComplexF64

    wrong_rows = VecOp(x -> length(x) == 1 ? reshape([1.0, 2.0], 2, 1) : ones(length(x)))
    @test_throws DimensionMismatch chebfun(Float64, wrong_rows, tiny, "novectorcheck")
    wrong_width = VecOp(x -> length(x) == 3 || all(<=(0), x) ? x : hcat(x, x))
    @test_throws DimensionMismatch chebfun(Float64, wrong_width, [-1, 0, 1], "novectorcheck")
end

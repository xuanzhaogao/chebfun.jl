using Test, Chebfun1D
using ChebfunCore: VecOp, Chebyshev2, ApproximationOptions, approximate, chebpts, ChebTech1, ChebTech2

@testset "Legacy local retry assembles real coefficients" begin
    callback(x) = x == -0.357998918959666 ?
        complex(0.5 + 0.25cos(x), 1e-17) : 0.5 + 0.25cos(x)
    for tech in (ChebTech1, ChebTech2)
        for op in (callback, [callback])
            f = chebfun(op, [-1, 1], "tech", tech)
            @test eltype(coefficients(f, 1)) === Float64
            @test measure(f, 0.05, 0.95) == 2.0
        end
    end
end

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
        @test eltype(coefficients(g, 1)) === (iszero(a) ? Float64 : ComplexF64)
        @test isreal(g) == iszero(a)
    end

    # Only the later nested grid returns the wider type.
    wider(x) = x > 0.96 && x < 0.99 ? complex(sin(50x), 0.0) : sin(50x)
    f = chebfun(wider, domain)
    @test eltype(coefficients(f, 1)) === Float64
    @test isreal(f)
    @test coefficients(f, 1) == coefficients(chebfun(ComplexF64, wider, domain), 1)
    @test_throws InexactError chebfun(Float64, wider, domain)

    late_piece(x) = x <= 0 ? sin(x) : complex(sin(x), x^3)
    pieces = chebfun(late_piece, [-1, 0, 1])
    @test eltype(coefficients(pieces, 1)) === Float64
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

@testset "Initial complex samples are used without replay" begin
    requests = Int[]
    op = VecOp(x -> begin
        push!(requests, length(x))
        length(requests) == 1 ? complex.(x.^2) : 2 .* x.^2
    end)
    f = chebfun(op, [-1, 1], "novectorcheck", "sampleTest", false)
    @test requests == [17, 2]
    @test f(0.25) ≈ 0.0625 atol=8eps()
    @test eltype(coefficients(f, 1)) === Float64
    @test eltype(pointvalues(f)) === Float64

    empty!(requests)
    f = chebfun(op, [-1, 1], 17, "novectorcheck")
    @test requests == [17, 2]
    @test f(0.25) ≈ 0.0625 atol=8eps()
    @test eltype(coefficients(f, 1)) === Float64

    empty!(requests)
    later = VecOp(x -> begin
        push!(requests, length(x))
        length(x) == 17 ? sin.(50x) : complex.(sin.(50x), x)
    end)
    f = chebfun(later, [-1, 1], "novectorcheck", "resampling", "on")
    @test requests[1:4] == [17, 33, 17, 33]
    @test f(0.25) ≈ sin(12.5) + 0.25im atol=1e-13
end

@testset "Fixed-type VecOp checks the raw layout" begin
    op = VecOp(x -> length(x) <= 17 ? sin.(50x) : reshape(sin.(50x), :, 1))
    for T in (Float64, ComplexF64)
        @test_throws DimensionMismatch chebfun(T, op, [-1, 1], "resampling", "on")
    end
    endpoints = VecOp(x -> length(x) == 2 ? reshape(x, :, 1) : x)
    @test_throws DimensionMismatch chebfun(Float64, endpoints, [-1, 1], 17, "novectorcheck")
end

@testset "Fixed-type pointwise callbacks check the raw layout" begin
    endpoints(x) = abs(x) == 1 ? (1 + x^2,) : 1 + x^2
    grid(x) = x < 0 ? [x] : reshape([x], 1, 1)
    tuple_width(x) = x < 0 ? (x,) : (x, x)
    for T in (Float64, ComplexF64)
        @test_throws DimensionMismatch chebfun(T, endpoints, [-1, 1], 17, "chebkind", 1)
        @test_throws DimensionMismatch chebfun(T, grid, [-1, 1], 17, "chebkind", 1)
        @test_throws DimensionMismatch chebfun(T, tuple_width, [-1, 1], 17, "chebkind", 1)
    end
end

@testset "Mixed periodic composition of real-valued fits" begin
    p = chebfun(cospi, [-1, 1], "periodic")
    q = chebfun(x -> complex(sinpi(x)), [-1, 1])
    add(x::Float64, y::Float64) = x + y
    add_grid(x::Matrix{Float64}, y::Matrix{Float64}) = x + y
    for op in (add, VecOp(add_grid))
        @test compose(p, op, q)(0.25) ≈ sqrt(2) atol=64eps()
    end
    @test eltype(coefficients(q, 1)) === Float64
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
    for (f, T) in ((truncated, ComplexF64), (inferred, Float64), (split, ComplexF64))
        @test eltype(pointvalues(f)) === T
        @test all(k -> eltype(coefficients(f, k)) === T, 1:length(breakpoints(f))-1)
        @test isreal(f)
    end
end

@testset "Strict chopping uses real ordering for real-valued coefficients" begin
    op(x) = (ComplexF64(1 + x), ComplexF64(1 - 2x))
    f = chebfun(op, [-1, 1], "happinessCheck", "strict", "sampleTest", false)
    @test length(f) == 2
    @test f(0.25) == [1.25 0.5]
    @test eltype(coefficients(f, 1)) === Float64
end

@testset "First-kind fits preserve exact reality" begin
    real_fit = chebfun(exp, [-1, 1], 17, "chebkind", 1)
    complex_fit = chebfun(x -> ComplexF64(exp(x)), [-1, 1], 17, "chebkind", 1)
    @test isreal(complex_fit)
    @test coefficients(complex_fit, 1) == coefficients(real_fit, 1)
    @test eltype(coefficients(complex_fit, 1)) === Float64

    # The FFTW 3.3.8 fallback must also give real values to legacy callbacks.
    fit = chebfun(ComplexF64, x -> ComplexF64(2 + exp(x)), [-1, 1], 17, "chebkind", 1)
    twice(x::Float64) = 2x
    @test isreal(fit)
    @test compose(fit, twice)(0.25) ≈ twice(2 + exp(0.25)) atol=64eps()
    @test Chebfun1D.reallog(fit)(0.25) ≈ log(2 + exp(0.25)) atol=64eps()
    @test eltype(coefficients(fit, 1)) === ComplexF64
end

@testset "Legacy hooks receive real arrays from real-valued fits" begin
    for kind in (1, 2)
        sizes = Int[]
        function happy(f, values::Matrix{Float64}, data, pref)
            @test isreal(f)
            @test eltype(f.coeffs) === Float64
            @test only(data.vscale) ≈ maximum(abs, values) rtol=8eps()
            push!(sizes, size(values, 1))
            return length(sizes) == 2, 3
        end
        f = chebfun(x -> complex(1 + x^2), [-1, 1], "chebkind", kind,
                    "happinessCheck", happy)
        @test sizes == [17, kind == 1 ? 51 : 33]
        @test eltype(coefficients(f, 1)) === Float64
        @test f(0.25) ≈ 1.0625 atol=8eps()
    end

    seen = Int[]
    function refiner(op, previous::Matrix{Float64}, pref)
        push!(seen, size(previous, 1))
        n = isempty(previous) ? 17 : 33
        return complex.(1 .+ chebpts(n).^2), false
    end
    f = chebfun(x -> complex(1 + x^2), [-1, 1], "refinementFunction", refiner,
                "happinessCheck", (f, v::Matrix{Float64}, d, p) -> (size(v, 1) == 33, 3))
    @test seen == [0, 17]
    @test eltype(coefficients(f, 1)) === Float64
    @test f(0.25) ≈ 1.0625 atol=8eps()
end

@testset "Legacy root filters receive a real polynomial" begin
    fit = chebfun(x -> complex(x - 0.25), [-1, 1])
    function filter_root(r::Vector{Float64}, tech)
        @test tech.coeffs isa Matrix{Float64}
        return r
    end
    @test roots(fit.funs[1], "filter", filter_root) ≈ [0.25] atol=8eps()
    @test eltype(coefficients(fit, 1)) === Float64
end

@testset "Real-only operations on exactly real complex fits" begin
    jump = chebfun(x -> complex(x < 0 ? -1.0 : 1.0), [-1, 0, 1], "extrapolate", true)
    @test roots(jump) == [0.0]
    x = chebfun(t -> complex(t), [-1, 1])
    y = chebfun(t -> complex(2 + t), [-1, 1])
    @test atan(x, y)(0.25) ≈ atan(0.25, 2.25) atol=16eps()
    @test inv(y)(2.25) ≈ 0.25 atol=16eps()
    @test eltype(coefficients(y, 1)) === Float64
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

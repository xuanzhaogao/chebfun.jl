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

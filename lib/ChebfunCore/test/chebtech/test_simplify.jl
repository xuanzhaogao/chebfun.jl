# Port of tests/chebtech/test_simplify.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, feval, simplify, msqrt, mnorm

@testset "chebtech/simplify" begin
    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Tolerance for passing to simplify:
    simptol = 1e-6

    for testclass in (ChebTech1, ChebTech2)
        # Test pathological inputs.

        # Empty CHEBTECH objects should be left alone.
        f = make(testclass)
        g = simplify(f)
        @test isequal(f, g)

        # Unhappy CHEBTECH objects should be left alone.
        f = make(testclass, x -> msqrt(x))
        g = simplify(f)
        @test !f.ishappy && isequal(f, g)

        # Test for a scalar-valued function:
        f = make(testclass, x -> sin(100 * (x + 0.1)))
        g = simplify(f, simptol)
        @test abs(g.coeffs[end]) != 0
        @test length(g) < length(f)
        @test mnorm(feval(f, x) - feval(g, x), Inf) < 1e2 * simptol * vscale(f)[1]

        # Lengths of simplifications should be invariant under scaling:
        f1 = 1e-8 * f
        g1 = simplify(f1, simptol)
        @test all(abs.(g1.coeffs) .>= eps() * vscale(g1)[1])
        @test length(g1) == length(g)

        f2 = 1e8 * f
        g2 = simplify(f2, simptol)
        @test all(abs.(g2.coeffs) .>= eps() * vscale(g2)[1])
        @test length(g2) == length(g)

        # Test for an array-valued function:
        f = make(testclass, x -> [sin(100 * (x + 0.1)), cos(100 * (x + 0.1)), exp(x)])
        g = simplify(f, simptol)
        @test any(abs.(g.coeffs[1, :]) .!= 0)
        @test length(g) < length(f)
        @test mnorm(feval(f, x) - feval(g, x), Inf) < 10 * maximum(simptol .* vscale(f))

        # Try a contrived example which will leave a length 1 CHEBTECH:
        f = make(testclass, x -> sin(100 * (x + 0.1)))
        g = simplify(f, 1e20)
        @test length(g) == 1

        # Check that a long identically-zero CHEBTECH simplifies correctly:
        f = make(testclass, x -> 0 * x, nothing, MStruct(fixedLength = 8))
        g = simplify(f)
        @test all(iszero(g)) && (length(g) == 1)
    end
end

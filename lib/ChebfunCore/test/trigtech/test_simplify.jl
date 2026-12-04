# Port of tests/trigtech/test_simplify.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, mnorm, MStruct

@testset "trigtech/simplify" begin
    pref = techPref(TrigTech)

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Tolerance for passing to simplify:
    simptol = 1e-6

    # Test pathological inputs.

    # Empty TRIGTECH objects should be left alone.
    f = make(TrigTech)
    g = simplify(f)
    @test isequal(f, g)

    # Unhappy TRIGTECH objects should be left alone.
    f = make(TrigTech, x -> sin(x))
    g = simplify(f)
    @test !f.ishappy && isequal(f, g)

    # Test for a scalar-valued function:
    f = make(TrigTech, x -> exp(sin(2 * pi * x)) + exp(cos(3 * pi * x)))
    g = simplify(f, simptol)
    @test abs(g.coeffs[end]) != 0
    @test length(g) < length(f)
    @test norm(feval(f, x) - feval(g, x), Inf) < 1e1 * simptol * vscale(f)[1]

    # Lengths of simplifications should be invariant under scaling:
    f1 = 1e-8 * f
    g1 = simplify(f1, simptol)
    @test length(g1) == length(g)

    f2 = 1e8 * f
    g2 = simplify(f2, simptol)
    @test length(g2) == length(g)

    # Test for an array-valued function:
    f = make(TrigTech, x -> [exp(sin(2 * pi * x)), exp(cos(3 * pi * x)), 3 / (4 - cos(pi * x))])
    g = simplify(f, simptol)
    @test any(abs.(g.coeffs[1, :]) .!= 0)
    @test length(g) < length(f)
    @test all(mnorm(feval(f, x) - feval(g, x), Inf) < 10 * maximum(simptol .* vscale(f)))

    # Try a contrived example which will return a length 1 trigtech.
    f = make(TrigTech, x -> sin(100 * pi * (x + 0.1)))
    g = simplify(f, 1e20)
    @test length(g) == 1

    # Check that a long identically-zero TRIGTECH simplifies correctly:
    f = make(TrigTech, x -> 0 * x, nothing, MStruct(fixedLength = 8))
    g = simplify(f)
    @test all(iszero(g)) && (length(g) == 1)

    # Check simplification of even trigtech
    f = make(TrigTech, ones(8))
    g = simplify(f)
    @test all(g.values .== 1)
end

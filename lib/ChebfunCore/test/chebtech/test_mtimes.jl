# Port of tests/chebtech/test_mtimes.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, feval

@testset "chebtech/mtimes" begin
    pref = techPref(ChebTech2)
    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # A random number to use as an arbitrary scalar multiplier.
    alpha = randn() + im * randn()

    errinfo(f) = try
        f()
        ("", "")
    catch ME
        ME isa ChebfunError ? (ME.identifier, ME.message) : ("", string(ME))
    end

    for testclass in (ChebTech1, ChebTech2)
        # Check operation in the face of empty arguments.

        f = make(testclass, x -> sin(x), nothing, pref)
        g = make(testclass)
        @test isempty(f * []) && isempty([] * f) && isempty(2 * g) && isempty(g * 2)

        # Check operation for scalar chebtech objects.

        f = make(testclass, x -> sin(x), nothing, pref)
        g1 = alpha * f
        g2 = f * alpha
        @test isequal(g1, g2)

        g_exact = x -> alpha .* sin.(x)
        @test maximum(abs.(feval(g1, x) - g_exact(x))) < 10 * vscale(g1)[1] * eps()

        g = 0 * f
        @test all(g.coeffs .== 0)

        # Check operation for array-valued chebtech objects.

        f = make(testclass, x -> [sin(x), cos(x), exp(x)], nothing, pref)
        g1 = alpha * f
        g2 = f * alpha
        @test isequal(g1, g2)

        g_exact = x -> alpha .* [sin.(x) cos.(x) exp.(x)]
        err = abs.(feval(g1, x) - g_exact(x))
        @test maximum(err) < 10 * maximum(vscale(g1) * eps())

        g = 0 * f
        @test all(g.coeffs .== 0)

        A = randn(3, 3)
        g = f * A
        g_exact = x -> [sin.(x) cos.(x) exp.(x)] * A
        err = abs.(feval(g, x) - g_exact(x))
        @test maximum(err) < 10 * maximum(vscale(g) * eps())

        # Verify error handling and corner cases.

        # Multiply non-scalar double and chebtech.
        f = make(testclass, x -> exp(x))
        @test errinfo(() -> [1 2 3] * f) ==
              ("CHEBFUN:CHEBTECH:mtimes:size", "Inner matrix dimensions must agree.")

        # Multiply chebtech and non-scalar double with mismatching dimensions.
        f = make(testclass, x -> [sin(x), cos(x)])
        @test errinfo(() -> f * [1; 2; 3]) ==
              ("CHEBFUN:CHEBTECH:mtimes:size2", "Inner matrix dimensions must agree.")

        # Using * for multiplication of two chebtech objects.
        g = make(testclass, x -> x)
        @test errinfo(() -> f * g)[2] == "Use .* to multiply CHEBTECH objects."

        # Using * to multiply a chebtech and something else.
        @test errinfo(() -> f * UInt8(128))[2] ==
              "mtimes does not know how to multiply a CHEBTECH and a uint8."
    end
end

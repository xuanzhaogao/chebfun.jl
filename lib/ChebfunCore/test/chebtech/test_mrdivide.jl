# Port of tests/chebtech/test_mrdivide.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, feval, feval_mat, evalop, innerProduct, mnorm

@testset "chebtech/mrdivide" begin
    pref = techPref(ChebTech2)
    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Random number to use as a scalar constant.
    alpha = -0.194758928283640 + 0.075474485412665im

    errid(f) = try
        f()
        ""
    catch ME
        ME isa ChebfunError ? ME.identifier : string(ME)
    end

    for testclass in (ChebTech1, ChebTech2)
        # Check division of a chebtech object by a numeric array.

        f_op = x -> [sin(x), cos(x)]
        f = make(testclass, f_op, nothing, pref)
        @test isnan(f / 0)

        g = f / alpha
        g_exact = x -> evalop(f_op, x) ./ alpha
        @test mnorm(feval(g, x) - g_exact(x), Inf) < 10 * maximum(vscale(g) * eps())

        # A "least-squares" case where the solution is obvious.
        I2 = Matrix(1.0I, 2, 2)
        g = f / I2
        err = g * I2 - f
        @test maximum(abs.(feval(err, x))) < 10 * maximum(vscale(g) * eps())

        # A less trivial least-squares case for which we still know the answer.
        A = [1 1]
        g = f / A
        g_exact = x -> (sin.(x) + cos.(x)) / 2
        @test mnorm(feval(g, x) - g_exact(x), Inf) < 10 * maximum(vscale(g) * eps())

        # Check division of a numeric array by a chebtech object.

        f = make(testclass, x -> sin(x))
        g = alpha / f
        @test abs(innerProduct(f, g)[1] - alpha) < 10 * maximum(vscale(g) * eps())

        f = make(testclass, x -> [sin(2 * pi * x), cos(2 * pi * x)])
        g = [1 1] / f
        g_exact = x -> (sin.(2 * pi * x) + cos.(2 * pi * x))
        @test mnorm(feval(g, x) - g_exact(x), Inf) < 1e2 * maximum(vscale(g) * eps())

        # Check error conditions.

        # Catch dimension mismatch errors.
        @test errid(() -> f / [1 2 3]) == "CHEBFUN:CHEBTECH:mrdivide:size"

        # Can't do f/g if both f and g are chebtech objects.
        f = make(testclass, x -> sin(x))
        g = make(testclass, x -> cos(x))
        @test errid(() -> f / g) == "CHEBFUN:CHEBTECH:mrdivide:chebtechDivChebtech"

        # Can't call mrdivide on a chebtech and a non-chebtech or non-double
        # object.
        f = make(testclass, x -> sin(x))
        @test errid(() -> f / true) == "CHEBFUN:CHEBTECH:mrdivide:badArg"
    end
end

# Port of tests/chebtech/test_rdivide.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, feval, feval_mat, evalop, prolong, mnorm

@testset "chebtech/rdivide" begin
    pref = techPref(ChebTech2)
    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Random numbers to use as arbitrary constants.
    alpha = -0.194758928283640 + 0.075474485412665im
    beta = -0.526634844879922 - 0.685484380523668im

    # Test the division of a CHEBTECH F, specified by F_OP, by a scalar ALPHA.
    function test_div_function_by_scalar(f, f_op, alpha, x)
        g = f ./ alpha
        g_exact = x -> evalop(f_op, x) ./ alpha
        return mnorm(feval_mat(g, x) - g_exact(x), Inf) < 10 * maximum(vscale(g) * eps())
    end

    # Test the division of a scalar ALPHA by a CHEBTECH, specified by F_OP.
    function test_div_scalar_by_function(alpha, f, f_op, x)
        g = alpha ./ f
        g_exact = x -> alpha ./ evalop(f_op, x)
        return mnorm(feval_mat(g, x) - g_exact(x), Inf) < 10 * maximum(vscale(g) * eps())
    end

    # Test the division of two CHEBTECH objects F and G, specified by F_OP and
    # G_OP.
    function test_div_function_by_function(f, f_op, g, g_op, x)
        h = f ./ g
        h_exact = x -> evalop(f_op, x) ./ evalop(g_op, x)
        # (1e2 is enough except solely for test 10, which requires bigger)
        return mnorm(feval_mat(h, x) - h_exact(x), Inf) < 1e4 * maximum(vscale(h) * eps())
    end

    errid(f) = try
        f()
        ""
    catch ME
        ME isa ChebfunError ? ME.identifier : string(ME)
    end

    for testclass in (ChebTech1, ChebTech2)
        # Check division by single scalars.

        f_op = x -> sin(x)
        f = make(testclass, f_op, nothing, pref)
        @test test_div_function_by_scalar(f, f_op, alpha, x)

        g = f ./ 0
        @test isnan(g)

        f_op = x -> [sin(x), cos(x)]
        f = make(testclass, f_op, nothing, pref)
        @test test_div_function_by_scalar(f, f_op, alpha, x)

        g = f ./ 0
        @test isnan(g)

        # Check division by a row matrix of scalars in the case of an
        # array-valued chebtech object.

        g = f ./ [alpha beta]
        g_exact = x -> [sin.(x) ./ alpha cos.(x) ./ beta]
        @test mnorm(feval(g, x) - g_exact(x), Inf) < 10 * eps()

        g = f ./ [alpha 0]
        @test isnan(g) && !any(isnan.(g.coeffs[:, 1])) && all(isnan.(g.coeffs[:, 2]))

        # Check division of a scalar by a chebtech object.

        f_op = x -> exp(x)
        f = make(testclass, x -> exp(x), nothing, pref)
        @test test_div_scalar_by_function(alpha, f, f_op, x)

        # Check division of two chebtech objects.

        g_op = x -> exp(x)
        g = make(testclass, g_op, nothing, pref)

        f_op = x -> exp(x) - 1
        f = make(testclass, f_op, nothing, pref)
        @test test_div_function_by_function(f, f_op, g, g_op, x)

        f_op = x -> 1 / (1 + x^2)
        f = make(testclass, f_op, nothing, pref)
        @test test_div_function_by_function(f, f_op, g, g_op, x)

        f_op = x -> cos(1e4 * x)
        f = make(testclass, f_op, nothing, pref)
        @test test_div_function_by_function(f, f_op, g, g_op, x)

        f_op = t -> sinh(t * exp(2 * pi * im / 6))
        f = make(testclass, f_op, nothing, pref)
        @test test_div_function_by_function(f, f_op, g, g_op, x)

        # Check proper behavior under error conditions.

        # Can't divide by a scalar matrix with multiple rows.
        f = make(testclass, x -> sin(x), nothing, pref)
        @test errid(() -> f ./ [1; 2]) == "CHEBFUN:CHEBTECH:rdivide:size"

        # Can't divide by a scalar row matrix if the column counts don't match.
        f = make(testclass, x -> [sin(x), cos(x)], nothing, pref)
        @test errid(() -> f ./ [1 2 3]) == "CHEBFUN:CHEBTECH:rdivide:size"

        # Check that direct construction and RDIVIDE give comparable results.

        tol = 100 * eps()
        f = make(testclass, x -> sin(x), nothing, pref)
        h1 = f ./ alpha
        h2 = make(testclass, x -> sin(x) / alpha, nothing, pref)
        @test mnorm(h1.coeffs - h2.coeffs, Inf) < tol

        g = make(testclass, x -> exp(x), nothing, pref)
        h1 = f ./ g
        h2 = make(testclass, x -> sin(x) / exp(x), nothing, pref)
        maxlengthtmp = max(length(h1), length(h2))
        h1 = prolong(h1, maxlengthtmp)
        h2 = prolong(h2, maxlengthtmp)
        @test mnorm(h1.coeffs - h2.coeffs, Inf) < tol
    end
end

# Port of tests/chebtech/test_minus.m
using ChebfunCore, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: make, techPref, vscale, feval_mat, evalop, mnorm

@testset "chebtech/minus" begin
    pref = techPref(ChebTech2)
    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # A random number to use as an arbitrary additive constant.
    alpha = randn() + im * randn()

    # Test the subtraction of a CHEBTECH F, specified by F_OP, to and from a
    # scalar ALPHA using a grid of points X in [-1  1] for testing samples.
    function test_sub_function_and_scalar(f, f_op, alpha, x)
        g1 = f - alpha
        g2 = alpha - f
        r1 = isequal(g1, -g2)
        g_exact = x -> evalop(f_op, x) .- alpha
        r2 = mnorm(feval_mat(g1, x) - g_exact(x), Inf) <= 10 * maximum(vscale(g1) * eps())
        return [r1, r2]
    end

    # Test the subtraction of two CHEBTECH objects F and G, specified by F_OP
    # and G_OP, using a grid of points X in [-1  1] for testing samples.
    function test_sub_function_and_function(f, f_op, g, g_op, x)
        h1 = f - g
        h2 = g - f
        r1 = isequal(h1, -h2)
        h_exact = x -> evalop(f_op, x) - evalop(g_op, x)
        r2 = mnorm(feval_mat(h1, x) - h_exact(x), Inf) <= 1e4 * maximum(vscale(h1) * eps())
        return [r1, r2]
    end

    for testclass in (ChebTech1, ChebTech2)
        # Check operation in the face of empty arguments.
        f = make(testclass)
        g = make(testclass, x -> x, nothing, pref)
        @test isempty(f - f) && isempty(f - g) && isempty(g - f)

        # Check subtraction with scalars.
        f_op = x -> sin(x)
        f = make(testclass, f_op, nothing, pref)
        @test all(test_sub_function_and_scalar(f, f_op, alpha, x))

        # Check subtraction of two chebtech objects.
        f_op = x -> 0.0
        f = make(testclass, f_op, nothing, pref)
        @test all(test_sub_function_and_function(f, f_op, f, f_op, x))

        f_op = x -> exp(x) - 1
        f = make(testclass, f_op, nothing, pref)

        g_op = x -> 1 / (1 + x^2)
        g = make(testclass, g_op, nothing, pref)
        @test all(test_sub_function_and_function(f, f_op, g, g_op, x))

        g_op = x -> cos(1e4 * x)
        g = make(testclass, g_op, nothing, pref)
        @test all(test_sub_function_and_function(f, f_op, g, g_op, x))

        g_op = t -> sinh(t * exp(2 * pi * im / 6))
        g = make(testclass, g_op, nothing, pref)
        @test all(test_sub_function_and_function(f, f_op, g, g_op, x))

        # Check operation for array-valued chebtech objects.
        f_op = x -> [0.0, 0.0, 0.0]
        f = make(testclass, f_op, nothing, pref)
        @test all(test_sub_function_and_function(f, f_op, f, f_op, x))

        f_op = x -> [sin(x), cos(x), exp(x)]
        f = make(testclass, f_op, nothing, pref)
        @test all(test_sub_function_and_scalar(f, f_op, alpha, x))

        g_op = x -> [cosh(x), airyai(im * x), sinh(x)]
        g = make(testclass, g_op, nothing, pref)
        @test all(test_sub_function_and_function(f, f_op, g, g_op, x))

        # This works by implicit expansion (MATLAB R2016b and above).
        g_op = x -> sin(x)
        g = make(testclass, g_op, nothing, pref)
        ok = try
            h = f - g
            true
        catch
            false
        end
        @test ok

        # Check that direct construction and MINUS give comparable results.
        tol = 10 * eps()
        f = make(testclass, x -> x, nothing, pref)
        g = make(testclass, x -> cos(x) - 1, nothing, pref)
        h1 = f - g
        h2 = make(testclass, x -> x - (cos(x) - 1), nothing, pref)
        h3 = h1 - h2
        @test mnorm(h3.coeffs, Inf) < tol

        # Check that subtracting a CHEBTECH and an unhappy CHEBTECH gives an
        # unhappy result.
        f = make(testclass, x -> cos(x + 1))    # Happy
        g = make(testclass, x -> sqrt(x + 1))   # Unhappy
        h = f - g  # Subtract unhappy from happy.
        @test (!g.ishappy) && (!h.ishappy)
        h = g - f  # Subtract happy from unhappy.
        @test (!g.ishappy) && (!h.ishappy)
    end
end

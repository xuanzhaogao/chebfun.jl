# Port of tests/trigtech/test_plus.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, evalop, mnorm

@testset "trigtech/plus" begin
    pref = techPref(TrigTech)

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # A random number to use as an arbitrary additive constant.
    alpha = -0.194758928283640 + 0.075474485412665im

    # Test the addition of a TRIGTECH F, specified by F_OP, to a scalar ALPHA
    # using a grid of points X in [-1  1] for testing samples.
    function test_add_function_to_scalar(f, f_op, alpha, x)
        g1 = f + alpha
        g2 = alpha + f
        r1 = isequal(g1, g2)
        g_exact = x -> f_op(x) .+ alpha
        r2 = mnorm(feval(g1, x) - evalop(g_exact, x), Inf) <= 1000 * maximum(vscale(g1) .* eps())
        return [r1, r2]
    end

    # Test the addition of two TRIGTECH objects F and G, specified by F_OP and
    # G_OP, using a grid of points X in [-1  1] for testing samples.
    function test_add_function_to_function(f, f_op, g, g_op, x)
        h1 = f + g
        h2 = g + f
        r1 = isequal(h1, h2)
        h_exact = x -> f_op(x) .+ g_op(x)
        r2 = mnorm(feval(h1, x) - evalop(h_exact, x), Inf) <= 1e3 * maximum(vscale(h1) .* eps())
        return [r1, r2]
    end

    # Check operation in the face of empty arguments.
    f = make(TrigTech)
    g = make(TrigTech, x -> x, nothing, pref)
    @test isempty(f + f) && isempty(f + g) && isempty(g + f)

    # Check addition with scalars with odd expansion.
    f_op = x -> exp(sin(pi * x))
    f = make(TrigTech, f_op, nothing, pref)
    @test all(test_add_function_to_scalar(f, f_op, alpha, x))

    # Check addition with scalars with even expansion.
    f_op = x -> cos(2 * pi * x) + 2 * cos(pi * x)
    # Force f to be constructed with even coefficients.
    f = make(TrigTech, ValsCoeffs(nothing, [1, 1, 0, 1]), nothing, pref)
    @test all(test_add_function_to_scalar(f, f_op, alpha, x))

    # Check addition of two TRIGTECH objects.
    f_op = x -> 0.0
    f = make(TrigTech, f_op, nothing, pref)
    @test all(test_add_function_to_function(f, f_op, f, f_op, x))

    f_op = x -> exp(cos(pi * x)) - 1
    f = make(TrigTech, f_op, nothing, pref)

    g_op = x -> sin(100 * pi * x)
    g = make(TrigTech, g_op, nothing, pref)
    @test all(test_add_function_to_function(f, f_op, g, g_op, x))

    g_op = x -> sin(cos(10 * pi * x))
    g = make(TrigTech, g_op, nothing, pref)
    @test all(test_add_function_to_function(f, f_op, g, g_op, x))

    # Check operation for array-valued TRIGTECH objects.
    f_op = x -> [0.0, 0.0, 0.0]
    f = make(TrigTech, f_op, nothing, pref)
    @test all(test_add_function_to_function(f, f_op, f, f_op, x))

    f_op = x -> [sin(10 * pi * x), sin(cos(pi * x)), exp(cos(pi * x))]
    f = make(TrigTech, f_op, nothing, pref)
    @test all(test_add_function_to_scalar(f, f_op, alpha, x))

    g_op = x -> [sin(pi * x), exp(im * pi * x) * exp(im * pi * x), cos(pi * x)]
    g = make(TrigTech, g_op, nothing, pref)
    @test all(test_add_function_to_function(f, f_op, g, g_op, x))

    # This should not fail with a dimension mismatch error (implicit
    # expansion, MATLAB >= 9.1).
    g_op = x -> sin(10 * x)
    g = make(TrigTech, g_op, nothing, pref)
    pass18 = try
        h = f + g
        true
    catch
        false
    end
    @test pass18

    # Check that direct construction and PLUS give comparable results.
    tol = 10 * eps()
    f = make(TrigTech, x -> sin(pi * cos(3 * pi * x)), nothing, pref)
    g = make(TrigTech, x -> cos(pi * sin(10 * pi * x)) - 1, nothing, pref)
    h1 = f + g
    h2 = make(TrigTech, x -> sin(pi * cos(3 * pi * x)) + (cos(pi * sin(10 * pi * x)) - 1), nothing, pref)
    @test mnorm(h1.coeffs - h2.coeffs, Inf) < tol

    # Check that adding a TRIGTECH and an unhappy TRIGTECH gives an
    # unhappy result.
    f = make(TrigTech, x -> cos(pi * x))    # Happy
    g = make(TrigTech, x -> cos(x))         # Unhappy
    h = f + g  # Add unhappy to happy.
    @test (!g.ishappy) && (!h.ishappy)
    h = g + f  # Add happy to unhappy.
    @test (!g.ishappy) && (!h.ishappy)

    # Test addition of array-valued scalar to array-valued TRIGTECH.
    f = make(TrigTech, x -> exp.([sin(pi * x), cos(pi * x), -sin(pi * x)^2]))
    g = f + [1 2 3]
    g_exact = x -> [exp(sin(pi * x)) + 1, exp(cos(pi * x)) + 2, exp(-sin(pi * x)^2) + 3]
    err = feval(g, x) - evalop(g_exact, x)
    @test norm(vec(err), Inf) < 10 * maximum(vscale(g) .* eps())

    # Test scalar expansion in TRIGTECH argument.
    f = make(TrigTech, x -> sin(pi * x))
    g = f + [1 2 3]
    g_exact = x -> [(1 + sin(pi * x)), (2 + sin(pi * x)), (3 + sin(pi * x))]
    err = feval(g, x) - evalop(g_exact, x)
    @test size(g.coeffs, 2) == 3 && norm(vec(err), Inf) < 10 * maximum(vscale(g) .* eps())
end

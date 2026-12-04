# Port of tests/trigtech/test_rdivide.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, evalop, mnorm, _trigtech_mlinspace

@testset "trigtech/rdivide" begin
    pref = techPref(TrigTech)
    errid = f -> try
        f(); ""
    catch e
        e isa ChebfunError ? e.identifier : sprint(showerror, e)
    end

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(10) .- 1

    # Random numbers to use as arbitrary constants.
    alpha = -0.194758928283640 + 0.075474485412665im
    beta = -0.526634844879922 - 0.685484380523668im

    # Test the division of a TRIGTECH F, specified by F_OP, by a scalar ALPHA
    # using a grid of points X in [-1  1] for testing samples.
    function test_div_function_by_scalar(f, f_op, alpha, x)
        g = f ./ alpha
        g_exact = x -> f_op(x) ./ alpha
        return mnorm(feval(g, x) - evalop(g_exact, x), Inf) < 100 * maximum(vscale(g) .* eps())
    end

    # Test the division of a scalar ALPHA by a TRIGTECH, specified by F_OP,
    # using a grid of points X in [-1  1] for testing samples.
    function test_div_scalar_by_function(alpha, f, f_op, x)
        g = alpha ./ f
        g_exact = x -> alpha ./ f_op(x)
        err = mnorm(feval(g, x) - evalop(g_exact, x), Inf)
        return err < 100 * maximum(vscale(g) .* eps())
    end

    # Test the division of two TRIGTECH objects F and G, specified by F_OP and
    # G_OP, using a grid of points X in [-1  1] for testing samples.
    function test_div_function_by_function(f, f_op, g, g_op, x)
        h = f ./ g
        h_exact = x -> f_op(x) ./ g_op(x)
        err = mnorm(feval(h, x) - evalop(h_exact, x), Inf)
        return err < 1e3 * maximum(vscale(h) .* eps())
    end

    # Check division by single scalars.
    f_op = x -> sin(10 * pi * x)
    f = make(TrigTech, f_op, nothing, pref)
    @test test_div_function_by_scalar(f, f_op, alpha, x)

    g = f ./ 0
    @test isnan(g)

    f_op = x -> [sin(10 * pi * x), sin(20 * pi * x)]
    f = make(TrigTech, f_op, nothing, pref)
    @test test_div_function_by_scalar(f, f_op, alpha, x)

    g = f ./ 0
    @test isnan(g)

    # Check division by a row matrix of scalars in the case of an array-valued
    # TRIGTECH object.
    g = f ./ [alpha beta]
    g_exact = x -> [sin(10 * pi * x) / alpha, sin(20 * pi * x) / beta]
    @test mnorm(feval(g, x) - evalop(g_exact, x), Inf) < 1e3 * eps()

    g = f ./ [alpha 0]
    @test isnan(g) && !any(isnan, g.coeffs[:, 1]) && all(isnan, g.coeffs[:, 2])

    # Check division of a scalar by a TRIGTECH object.
    f_op = x -> exp(cos(pi * x))
    f = make(TrigTech, x -> exp(cos(pi * x)), nothing, pref)
    @test test_div_scalar_by_function(alpha, f, f_op, x)

    # Check division of two TRIGTECH objects.
    g_op = x -> exp(cos(20 * pi * x))
    g = make(TrigTech, g_op, nothing, pref)

    f_op = x -> exp(cos(20 * pi * x)) - 1
    f = make(TrigTech, f_op, nothing, pref)
    @test test_div_function_by_function(f, f_op, g, g_op, x)

    f_op = x -> cos(1e3 * pi * x)
    f = make(TrigTech, f_op, nothing, pref)
    @test test_div_function_by_function(f, f_op, g, g_op, x)

    # Check proper behavior under error conditions.

    # Can't divide by a scalar matrix with multiple rows.
    f = make(TrigTech, x -> sin(x), nothing, pref)
    @test errid(() -> f ./ [1; 2]) == "CHEBFUN:TRIGTECH:rdivide:size"

    # Can't divide by a scalar row matrix if the column counts don't match.
    f = make(TrigTech, x -> [sin(x), cos(x)], nothing, pref)
    @test errid(() -> f ./ [1 2 3]) == "CHEBFUN:TRIGTECH:rdivide:size"

    # Check that direct construction and RDIVIDE give comparable results.
    tol = 100 * eps()

    xx = reshape(_trigtech_mlinspace(-1.0, 1.0, 10), 1, :)
    f = make(TrigTech, x -> sin(10 * pi * x), nothing, pref)
    h1 = f ./ alpha
    h2 = make(TrigTech, x -> sin(10 * pi * x) / alpha, nothing, pref)
    @test norm(feval(h1, xx) - feval(h2, xx), Inf) < tol

    g = make(TrigTech, x -> exp(cos(pi * x)), nothing, pref)
    h1 = f ./ g
    h2 = make(TrigTech, x -> sin(10 * pi * x) / exp(cos(pi * x)), nothing, pref)
    @test norm(feval(h1, xx) - feval(h2, xx), Inf) < tol
end

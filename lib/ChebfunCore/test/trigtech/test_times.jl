# Port of tests/trigtech/test_times.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, evalop, coeffs2vals, mnorm, with_warnings_off

@testset "trigtech/times" begin
    pref = techPref(TrigTech)
    errid = f -> try
        f(); ""
    catch e
        e isa ChebfunError ? e.identifier : sprint(showerror, e)
    end

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Random numbers to use as arbitrary multiplicative constants.
    alpha = -0.194758928283640 + 0.075474485412665im
    beta = -0.526634844879922 - 0.685484380523668im

    # Test the multiplication of a TRIGTECH F, specified by F_OP, by a scalar
    # ALPHA using a grid of points X in [-1  1] for testing samples.
    function test_mult_function_by_scalar(f, f_op, alpha, x)
        g1 = f .* alpha
        g2 = alpha .* f
        r1 = isequal(g1, g2)
        g_exact = x -> f_op(x) .* alpha
        r2 = mnorm(feval(g1, x) - evalop(g_exact, x), Inf) < 200 * maximum(vscale(g1) .* eps())
        return [r1, r2]
    end

    # Test the multiplication of two TRIGTECH objects F and G, specified by F_OP
    # and G_OP, using a grid of points X in [-1  1] for testing samples.  If
    # CHECKPOS is TRUE, an additional check is performed to ensure that the
    # values of the result are all nonnegative; otherwise, this check is
    # skipped.
    function test_mult_function_by_function(f, f_op, g, g_op, x, checkpos)
        h = f .* g
        h_exact = x -> f_op(x) .* g_op(x)
        r1 = mnorm(feval(h, x) - evalop(h_exact, x), Inf) < 1e5 * maximum(vscale(h) .* eps())
        if checkpos
            values = coeffs2vals(TrigTech, h.coeffs)
            # (MATLAB's >= compares the real parts of complex numbers.)
            return [r1, all(real.(values) .>= 0)]
        end
        return [r1]
    end

    # Check operation in the face of empty arguments.
    f = make(TrigTech)
    g = make(TrigTech, x -> sin(pi * x), nothing, pref)
    @test isempty(f .* f) && isempty(f .* g) && isempty(g .* f)

    # Check multiplication by scalars.
    f_op = x -> sin(cos(pi * x))
    f = make(TrigTech, f_op, nothing, pref)
    @test all(test_mult_function_by_scalar(f, f_op, alpha, x))

    f_op = x -> exp.([sin(pi * x), -cos(pi * x)])
    f = make(TrigTech, f_op, nothing, pref)
    @test all(test_mult_function_by_scalar(f, f_op, alpha, x))

    # Check multiplication by constant functions.
    f_op = x -> 3 / (4 - cos(pi * x))
    f = make(TrigTech, f_op, nothing, pref)
    g_op = x -> alpha
    g = make(TrigTech, g_op, nothing, pref)
    @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

    # This should fail with a dimension mismatch error from trigtech.mtimes().
    f_op = x -> [sin(pi * x), cos(pi * x)]
    f = make(TrigTech, f_op, nothing, pref)
    g_op = x -> [alpha, beta]
    g = make(TrigTech, g_op, nothing, pref)
    @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

    # Spot-check multiplication of two trigtech objects for a few test
    # functions.
    f_op = x -> 1.0
    f = make(TrigTech, f_op, nothing, pref)
    @test all(test_mult_function_by_function(f, f_op, f, f_op, x, false))

    f_op = x -> exp(cos(pi * x)) - 1
    f = make(TrigTech, f_op, nothing, pref)

    g_op = x -> 3 / (4 - cos(pi * x))
    g = make(TrigTech, g_op, nothing, pref)
    @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

    g_op = x -> cos(1e4 * pi * x)
    g = make(TrigTech, g_op, nothing, pref)
    @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

    g_op = x -> exp(im * 1e2 * pi * x)
    g = make(TrigTech, g_op, nothing, pref)
    @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

    # Check operation for array-valued trigtech objects.
    f_op = x -> [sin(pi * x), cos(30 * pi * x), 3 / (4 - cos(pi * x))]
    f = make(TrigTech, f_op, nothing, pref)
    g_op = x -> tanh(sin(pi * x) + cos(pi * x))
    g = make(TrigTech, g_op, nothing, pref)
    h1 = f .* g
    h2 = g .* f
    @test mnorm(h1.coeffs - h2.coeffs) < 10 * eps()
    h_exact = x -> g_op(x) .* f_op(x)
    err = feval(h1, x) - evalop(h_exact, x)
    @test maximum(abs.(vec(err))) < 100 * eps()

    g_op = x -> [tanh(sin(pi * x) + cos(pi * x)), sin(pi * x), exp(sin(pi * x))]
    g = make(TrigTech, g_op, nothing, pref)
    h = f .* g
    h_exact = x -> g_op(x) .* f_op(x)
    err = feval(h, x) - evalop(h_exact, x)
    @test maximum(abs.(vec(err))) < 100 * eps()

    # This should fail with a dimension mismatch error.
    g = make(TrigTech, x -> [sin(pi * x), cos(pi * x)], nothing, pref)
    @test errid(() -> f .* g) == "CHEBFUN:TRIGTECH:times:dim2"

    # Check specially handled cases, including some in which an adjustment for
    # positivity is performed.
    f_op = x -> exp(cos(pi * x)) + exp(im * 2 * pi * x)
    f = make(TrigTech, f_op, nothing, pref)
    @test all(test_mult_function_by_function(f, f_op, f, f_op, x, false))

    g_op = t -> conj(exp(cos(pi * t)) + exp(im * 2 * pi * t))
    g = conj(f)
    @test all(test_mult_function_by_function(f, f_op, g, g_op, x, true))

    f_op = x -> 1 + cos(pi * x)
    f = make(TrigTech, f_op, nothing, pref)
    @test all(test_mult_function_by_function(f, f_op, f, f_op, x, true))

    # Check that multiplication and direct construction give similar results.
    tol = 50 * eps()
    g_op = x -> 3 / (4 - cos(2 * pi * x))
    g = make(TrigTech, g_op, nothing, pref)
    h1 = f .* g
    h2 = make(TrigTech, x -> f_op(x) * g_op(x), nothing, pref)
    h2 = prolong(h2, length(h1))
    @test norm(h1.coeffs - h2.coeffs, Inf) < tol

    # Check that multiplying a TRIGTECH by an unhappy TRIGTECH gives an unhappy
    # result.
    with_warnings_off("all") do
        f = make(TrigTech, x -> exp(cos(pi * x)))    # Happy
        g = make(TrigTech, x -> x)   # Unhappy
        h = f .* g  # Multiply unhappy by happy.
        @test (!g.ishappy) && (!h.ishappy)
        h = g .* f  # Multiply happy by unhappy.
        @test (!g.ishappy) && (!h.ishappy)
    end
end

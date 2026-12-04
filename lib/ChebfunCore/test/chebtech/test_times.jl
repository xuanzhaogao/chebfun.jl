# Port of tests/chebtech/test_times.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, feval, feval_mat, evalop, prolong, coeffs2vals, linspace, mnorm, warning_off, warning_on

@testset "chebtech/times" begin
    pref = techPref(ChebTech2)
    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Random numbers to use as arbitrary multiplicative constants.
    alpha = -0.194758928283640 + 0.075474485412665im
    beta = -0.526634844879922 - 0.685484380523668im

    # Test the multiplication of a CHEBTECH F, specified by F_OP, by a scalar
    # ALPHA using a grid of points X in [-1  1] for testing samples.
    function test_mult_function_by_scalar(f, f_op, alpha, x)
        g1 = f .* alpha
        g2 = alpha .* f
        r1 = isequal(g1, g2)
        g_exact = x -> evalop(f_op, x) .* alpha
        r2 = mnorm(feval_mat(g1, x) - g_exact(x), Inf) < 10 * maximum(vscale(g1) * eps())
        return [r1, r2]
    end

    # Test the multiplication of two CHEBTECH objects F and G, specified by
    # F_OP and G_OP.  If CHECKPOS is TRUE, an additional check is performed to
    # ensure that the values of the result are all nonnegative.
    function test_mult_function_by_function(f, f_op, g, g_op, x, checkpos)
        h = f .* g
        h_exact = x -> evalop(f_op, x) .* evalop(g_op, x)
        tol = 1e4 * maximum(vscale(h) * eps())
        r = [mnorm(feval_mat(h, x) - h_exact(x), Inf) < tol]
        if checkpos
            values = coeffs2vals(typeof(h), h.coeffs)
            push!(r, all(real.(values) .>= -tol))
        end
        return r
    end

    errid(f) = try
        f()
        ""
    catch ME
        ME isa ChebfunError ? ME.identifier : string(ME)
    end

    for testclass in (ChebTech1, ChebTech2)
        # Check operation in the face of empty arguments.

        f = make(testclass)
        g = make(testclass, x -> x, nothing, pref)
        @test isempty(f .* f) && isempty(f .* g) && isempty(g .* f)

        # Check multiplication by scalars.

        f_op = x -> sin(x)
        f = make(testclass, f_op, nothing, pref)
        @test all(test_mult_function_by_scalar(f, f_op, alpha, x))

        f_op = x -> [sin(x), cos(x)]
        f = make(testclass, f_op, nothing, pref)
        @test all(test_mult_function_by_scalar(f, f_op, alpha, x))

        # Check multiplication by constant functions.

        f_op = x -> sin(x)
        f = make(testclass, f_op, nothing, pref)
        g_op = x -> alpha
        g = make(testclass, g_op, nothing, pref)
        @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

        f_op = x -> [sin(x), cos(x)]
        f = make(testclass, f_op, nothing, pref)
        g_op = x -> [alpha, beta]
        g = make(testclass, g_op, nothing, pref)
        @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

        # Spot-check multiplication of two chebtech objects for a few test
        # functions.

        f_op = x -> 1.0
        f = make(testclass, f_op, nothing, pref)
        @test all(test_mult_function_by_function(f, f_op, f, f_op, x, false))

        f_op = x -> exp(x) - 1
        f = make(testclass, f_op, nothing, pref)

        g_op = x -> 1 / (1 + x^2)
        g = make(testclass, g_op, nothing, pref)
        @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

        g_op = x -> cos(1e4 * x)
        g = make(testclass, g_op, nothing, pref)
        @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

        g_op = t -> sinh(t * exp(2 * pi * im / 6))
        g = make(testclass, g_op, nothing, pref)
        @test all(test_mult_function_by_function(f, f_op, g, g_op, x, false))

        # (Extra check, not in the MATLAB test: as in MATLAB, the product of
        # real chebtechs has real coefficients.)
        h = make(testclass, x -> exp(x) - 1) .* make(testclass, x -> 1 / (1 + x^2))
        @test isreal(h) && eltype(h.coeffs) <: Real
        h = make(testclass, x -> [sin(x), x^2]) .* make(testclass, x -> [cos(x), exp(x)])
        @test isreal(h) && eltype(h.coeffs) <: Real

        # Check operation for array-valued chebtech objects.

        f = make(testclass, x -> [sin(x), cos(x), exp(x)], nothing, pref)
        g = make(testclass, x -> tanh(x), nothing, pref)
        h1 = f .* g
        h2 = g .* f
        @test mnorm(h1.coeffs - h2.coeffs) < 10 * eps()

        h_exact = x -> [tanh.(x) .* sin.(x) tanh.(x) .* cos.(x) tanh.(x) .* exp.(x)]
        err = feval(h1, x) - h_exact(x)
        @test maximum(abs.(vec(err))) < 10 * eps()

        g = make(testclass, x -> [sinh(x), cosh(x), tanh(x)], nothing, pref)
        h = f .* g
        h_exact = x -> [sinh.(x) .* sin.(x) cosh.(x) .* cos.(x) tanh.(x) .* exp.(x)]
        err = feval(h, x) - h_exact(x)
        @test maximum(abs.(vec(err))) < 10 * eps()

        # This should fail with a dimension mismatch error.
        g = make(testclass, x -> [sinh(x), cosh(x)], nothing, pref)
        @test errid(() -> f .* g) == "CHEBFUN:CHEBTECH:times:dim2"

        # Check specially handled cases, including some in which an adjustment
        # for positivity is performed.

        f_op = t -> sinh(t * exp(2 * pi * im / 6))
        f = make(testclass, f_op, nothing, pref)
        @test all(test_mult_function_by_function(f, f_op, f, f_op, x, false))

        g_op = t -> conj(sinh(t * exp(2 * pi * im / 6)))
        g = conj(f)
        @test all(test_mult_function_by_function(f, f_op, g, g_op, x, true))

        f_op = x -> exp(x) - 1
        f = make(testclass, f_op, nothing, pref)
        @test all(test_mult_function_by_function(f, f_op, f, f_op, x, true))

        # Check that multiplication and direct construction give similar
        # results.

        tol = 50 * eps()
        g_op = x -> 1 / (1 + x^2)
        g = make(testclass, g_op, nothing, pref)
        h1 = f .* g
        h2 = make(testclass, x -> f_op(x) * g_op(x), nothing, pref)
        h2 = prolong(h2, length(h1))
        @test mnorm(h1.coeffs - h2.coeffs, Inf) < tol

        # Check that multiplying array valued chebtechs of moderate dimensions
        # work.
        f = make(testclass, x -> x)
        f8 = [f f f f f f f f]
        f20 = [f8 f8 f f f f]
        f8_2 = f8 .* f8
        f20_2 = f20 .* f20
        @test mnorm(f8_2.coeffs[:, 1] - f20_2.coeffs[:, 1], Inf) < tol

        # Check that multiplying a CHEBTECH by an unhappy CHEBTECH gives an
        # unhappy result.
        warning_off("all")    # Suppress expected warnings about unhappy operations.
        f = make(testclass, x -> cos(x + 1))    # Happy
        g = make(testclass, x -> sqrt(x + 1))   # Unhappy
        h = f .* g  # Multiply unhappy by happy.
        @test (!g.ishappy) && (!h.ishappy)
        h = g .* f  # Multiply happy by unhappy.
        @test (!g.ishappy) && (!h.ishappy)
        warning_on("all")     # Re-enable warnings.

        # Test polynomial multiplication results in the correct degree.
        xi = linspace(-1, 1, 4)
        y = make(testclass, x -> x)
        p1 = ((y - xi[2]) .* (y - xi[3]) .* (y - xi[4])) .^ 2
        p = (y - xi[1]) .* p1
        @test length(p) == 8 && length(p1) == 7
    end
end

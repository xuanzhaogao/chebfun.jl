# Port of tests/chebtech/test_restrict.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, vscale, feval, feval_mat, evalop, restrict, linspace, mnorm

@testset "chebtech/restrict" begin
    pref = techPref(ChebTech2)

    # Spot-check restriction of a given function to a given subinterval.
    function test_spotcheck_restrict(testclass, fun_op, subint, pref)
        # Perform restriction.
        f = make(testclass, fun_op, nothing, pref)
        g = restrict(f, subint)
        # Construct mapping from restricted subinterval to [-1, 1].
        a = subint[1]
        b = subint[2]
        map = t -> (2 / (b - a)) * (t - a) - 1
        # Sample on a grid of 100 points and check for accuracy.
        x = linspace(a, b, 100)
        y_exact = evalop(fun_op, x)
        y_approx = feval_mat(g, map.(x))
        return mnorm(y_exact - y_approx, Inf) < 1e3 * maximum(vscale(g) * eps())
    end

    errid(f) = try
        f()
        ""
    catch ME
        ME isa ChebfunError ? ME.identifier : string(ME)
    end

    for testclass in (ChebTech1, ChebTech2)
        # Check behavior for empty inputs.
        f = make(testclass)
        f = restrict(f, [-0.5 0.5])
        @test isempty(f)

        # Check behavior for non-subinterval inputs.
        f = make(testclass, x -> sin(x), nothing, pref)
        g = restrict(f, [-1 1])
        @test isequal(f, g)

        @test errid(() -> restrict(f, [-1, 3])) == "CHEBFUN:CHEBTECH:restrict:badInterval"
        @test errid(() -> restrict(f, [-2, 1])) == "CHEBFUN:CHEBTECH:restrict:badInterval"
        @test errid(() -> restrict(f, [-1 -0.25 0.3 0.1 1])) == "CHEBFUN:CHEBTECH:restrict:badInterval"

        # Spot-check a few functions
        @test test_spotcheck_restrict(testclass, x -> exp(x) - 1, [-0.2 0.1], pref)
        @test test_spotcheck_restrict(testclass, x -> 1 / (1 + x^2), [-0.7 0.9], pref)
        @test test_spotcheck_restrict(testclass, x -> cos(1e3 * x), [0.1 0.5], pref)
        @test test_spotcheck_restrict(testclass, t -> sinh(t * exp(2 * pi * im / 6)), [-0.4 1], pref)

        # Check multiple subinterval restriction.
        f = make(testclass, x -> sin(x) + sin(x^2), nothing, pref)
        g = restrict(f, [-0.7 0.3 0.8])
        h1 = restrict(f, [-0.7 0.3])
        h2 = restrict(f, [0.3 0.8])
        x = linspace(-1, 1, 100)
        err1 = mnorm(feval(g[1] - h1, x), Inf)
        err2 = mnorm(feval(g[2] - h2, x), Inf)
        tol = 10 * eps()
        @test err1 < tol && err2 < tol

        # Check operation for array-valued functions.
        @test test_spotcheck_restrict(testclass, x -> [sin(x), cos(x), exp(x)], [-1 -0.7], pref)

        f = make(testclass, x -> [sin(x), cos(x)], nothing, pref)
        g = restrict(f, [-0.6 0.1 1])
        h1 = restrict(f, [-0.6 0.1])
        h2 = restrict(f, [0.1 1])
        x = linspace(-1, 1, 100)
        err1 = mnorm(feval(g[1] - h1, x), Inf)
        err2 = mnorm(feval(g[2] - h2, x), Inf)
        tol = 10 * eps()
        @test err1 < tol && err2 < tol
    end
end

# Port of tests/chebtech/test_cumsum.m
using ChebfunCore, Test, LinearAlgebra, Random, Statistics
using ChebfunCore: make, techPref, vscale, coeffs2vals, feval, mnorm

@testset "chebtech/cumsum" begin
    pref = techPref(ChebTech2)
    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    for testclass in (ChebTech1, ChebTech2)
        # Spot-check antiderivatives for a couple of functions.  We verify that
        # the chebtech antiderivatives match the true ones up to a constant by
        # checking that the standard deviation of the difference between the
        # two on a large random grid is small. We also check that
        # feval(cumsum(f), -1) == 0 each time.

        f = make(testclass, x -> exp(x) - 1, nothing, pref)
        F = cumsum(f)
        F_ex = x -> exp.(x) .- x
        err = std(feval(F, x) - F_ex(x))
        tol = 20 * vscale(F)[1] * eps()
        @test (err < tol) && (abs(feval(F, -1)) < tol)

        f = make(testclass, x -> 1 / (1 + x^2), nothing, pref)
        F = cumsum(f)
        F_ex = x -> atan.(x)
        err = feval(F, x) - F_ex(x)
        tol = 10 * vscale(F)[1] * eps()
        @test (std(err) < tol) && (abs(feval(F, -1)) < tol)

        f = make(testclass, x -> cos(1e4 * x), nothing, pref)
        F = cumsum(f)
        F_ex = x -> sin.(1e4 * x) / 1e4
        err = feval(F, x) - F_ex(x)
        tol = 5e4 * vscale(F)[1] * eps()
        @test (std(err) < tol) && (abs(feval(F, -1)) < tol)

        z = exp(2 * pi * im / 6)
        f = make(testclass, t -> sinh(t * z), nothing, pref)
        F = cumsum(f)
        F_ex = t -> cosh.(t * z) / z
        err = feval(F, x) - F_ex(x)
        tol = 10 * vscale(F)[1] * eps()
        @test (std(err) < tol) && (abs(feval(F, -1)) < tol)

        # Check that applying cumsum() and direct construction of the
        # antiderivative give the same results (up to a constant).

        f = make(testclass, x -> sin(4 * x)^2, nothing, pref)
        F = make(testclass, x -> 0.5 * x - 0.0625 * sin(8 * x), nothing, pref)
        G = cumsum(f)
        err = G - F
        tol = 10 * vscale(G)[1] * eps()
        values = coeffs2vals(testclass, err.coeffs)
        @test (std(vec(values)) < tol) && (abs(feval(G, -1)) < tol)

        # Check that diff(cumsum(f)) == f and that cumsum(diff(f)) == f up to a
        # constant.

        f = make(testclass, x -> x * (x - 1) * sin(x) + 1, nothing, pref)
        g = diff(cumsum(f))
        err = feval(f, x) - feval(g, x)
        tol = 10 * vscale(g)[1] * eps()
        @test mnorm(err, Inf) < 100 * tol
        h = cumsum(diff(f))
        err = feval(f, x) - feval(h, x)
        tol = 10 * vscale(h)[1] * eps()
        @test (std(err) < tol) && (abs(feval(h, -1)) < tol)

        # Check operation for array-valued chebtech objects.

        f = make(testclass, x -> [sin(x), x^2, exp(im * x)], nothing, pref)
        F_exact = make(testclass, x -> [-cos(x), x^3 / 3, exp(im * x) / im], nothing, pref)
        F = cumsum(f)
        err = std(feval(F, x) - feval(F_exact, x); dims = 1)
        tol = 10 * maximum(vscale(F) * eps())
        @test (mnorm(vec(err), Inf) < tol) && all(abs.(feval(F, -1)) .< tol)
    end
end

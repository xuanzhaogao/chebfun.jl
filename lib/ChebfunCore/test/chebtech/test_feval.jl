# Port of tests/chebtech/test_feval.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, feval, mnorm, mmax

@testset "chebtech/feval" begin
    pref = techPref(ChebTech2)
    # Generate a few random points to use as test values.
    Random.seed!(7681)
    x = 2 .* rand(1000) .- 1

    for testclass in (ChebTech1, ChebTech2)
        # Spot-check values for a couple of functions.  We can only expect
        # accuracy on the order of the truncation level, so we use this as our
        # criterion.

        f = make(testclass, x -> exp(x) - 1, nothing, pref)
        f_exact = x -> exp.(x) .- 1
        @test mnorm(feval(f, x) - f_exact(x), Inf) < 10 * vscale(f)[1] * eps()

        f = make(testclass, x -> 1 / (1 + x^2), nothing, pref)
        f_exact = x -> 1 ./ (1 .+ x .^ 2)
        @test mnorm(feval(f, x) - f_exact(x), Inf) < 10 * vscale(f)[1] * eps()

        f = make(testclass, x -> cos(1e4 * x), nothing, pref)
        f_exact = x -> cos.(1e4 .* x)
        @test mnorm(feval(f, x) - f_exact(x), Inf) < 2e4 * vscale(f)[1] * eps()

        z = exp(2 * pi * im / 6)
        f = make(testclass, t -> sinh(t * z), nothing, pref)
        f_exact = t -> sinh.(t .* z)
        @test mnorm(feval(f, x) - f_exact(x), Inf) < 10 * vscale(f)[1] * eps()

        # Check row vector and matrix input.

        err = feval(f, permutedims(x)) - f_exact(permutedims(x))
        @test size(err) == (1, 1000) && mnorm(vec(err), Inf) < 10 * vscale(f)[1] * eps()

        x_mtx = reshape(x, 100, 10)
        err = feval(f, x_mtx) - f_exact(x_mtx)
        @test size(err) == (100, 10) && mnorm(vec(err), Inf) < 10 * vscale(f)[1] * eps()

        x_3mtx = reshape(x, 10, 10, 10)
        err = feval(f, x_3mtx) - f_exact(x_3mtx)
        @test size(err) == (10, 10, 10) && mnorm(vec(err), Inf) < 10 * vscale(f)[1] * eps()

        # Check operation for array-valued chebtech objects.

        f = make(testclass, x -> [sin(x), x^2, exp(im * x)], nothing, pref)
        f_exact = x -> [sin.(x) x .^ 2 exp.(im .* x)]
        err = feval(f, x) - f_exact(x)
        @test all(mmax(abs.(err)) .< 10 * maximum(vscale(f) * eps()))

        # Test for evaluating array-valued chebtech objects at matrix arguments if
        # the operation makes sense.
        f = make(testclass, x -> [sin(pi * x), cos(pi * x), exp(pi * x)], nothing, pref)
        x2 = [-1 0 1; 0.25 0.5 0.75]
        fx = feval(f, x2)
        f_exact = [0 0 0 -1 1 -1 exp(-pi) 1 exp(pi);
                   [1 sqrt(2) 1 1 0 -1] ./ sqrt(2) exp.(pi .* [0.25 0.5 0.75])]
        @test all(abs.(fx - f_exact) .< 10 * maximum(vscale(f) * eps()))
    end
end

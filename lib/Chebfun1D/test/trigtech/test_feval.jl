# Port of tests/trigtech/test_feval.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, evalop, mmax

@testset "trigtech/feval" begin
    pref = techPref(TrigTech)

    # Generate a few random points to use as test values.
    Random.seed!(7681)
    x = 2 .* rand(1000) .- 1

    # Spot-check values for a couple of functions.  We can only expect
    # accuracy on the order of the truncation level, so we use this as our
    # criterion.
    f = make(TrigTech, x -> 1.0, nothing, pref)
    f_exact = x -> 1.0
    @test norm(feval(f, x) - f_exact.(x), Inf) < 10 * vscale(f)[1] * eps()

    f = make(TrigTech, x -> sin(pi * x), nothing, pref)
    f_exact = x -> sin(pi * x)
    @test norm(feval(f, x) - f_exact.(x), Inf) < 10 * vscale(f)[1] * eps()

    f = make(TrigTech, x -> exp(cos(pi * x)) - 1, nothing, pref)
    f_exact = x -> exp(cos(pi * x)) - 1
    @test norm(feval(f, x) - f_exact.(x), Inf) < 10 * vscale(f)[1] * eps()

    f = make(TrigTech, x -> cos(100 * sin(pi * x)), nothing, pref)
    f_exact = x -> cos(100 * sin(pi * x))
    @test norm(feval(f, x) - f_exact.(x), Inf) < 1e3 * vscale(f)[1] * eps()

    f = make(TrigTech, x -> exp(im * pi * x), nothing, pref)
    f_exact = x -> exp(im * pi * x)
    @test norm(feval(f, x) - f_exact.(x), Inf) < 10 * vscale(f)[1] * eps()

    # Check that even expansions are working
    coeffs = [2, 0.25im, 5, -0.25im]
    f_exact = x -> 2 * cos(2 * pi * x) + 0.5 * sin(pi * x) + 5
    f = make(TrigTech, ValsCoeffs(nothing, coeffs), nothing, pref)
    @test norm(feval(f, x) - f_exact.(x), Inf) < 10 * vscale(f)[1] * eps()

    coeffs = [2, 0.25im, 5, -0.25im] + [2im, 0.25, 5im, 0.25]
    f_exact = x -> 2 * (1 + im) * cos(2 * pi * x) + 0.5 * (cos(pi * x) + sin(pi * x)) + 5 * (1 + im)
    f = make(TrigTech, ValsCoeffs(nothing, coeffs), nothing, pref)
    @test norm(feval(f, x) - f_exact.(x), Inf) < 10 * vscale(f)[1] * eps()

    # Check row vector and matrix input.
    xr = permutedims(x)
    err = feval(f, xr) - f_exact.(xr)
    @test size(err) == (1, 1000) && norm(vec(err), Inf) < 10 * vscale(f)[1] * eps()

    x_mtx = reshape(x, 100, 10)
    err = feval(f, x_mtx) - f_exact.(x_mtx)
    @test size(err) == (100, 10) && norm(vec(err), Inf) < 10 * vscale(f)[1] * eps()

    x_3mtx = reshape(x, 10, 10, 10)
    err = feval(f, x_3mtx) - f_exact.(x_3mtx)
    @test size(err) == (10, 10, 10) && norm(vec(err), Inf) < 10 * vscale(f)[1] * eps()

    # Check operation for array-valued trigtech objects.
    f = make(TrigTech, x -> [(2 + sin(pi * x)) * exp(im * pi * x), -(2 + sin(pi * x)) * exp(im * pi * x), 2 + sin(pi * x)], nothing, pref)
    f_exact = x -> [(2 + sin(pi * x)) * exp(im * pi * x), -(2 + sin(pi * x)) * exp(im * pi * x), 2 + sin(pi * x)]
    err = feval(f, x) - evalop(f_exact, x)
    @test all(mmax(abs.(err)) .< 10 * maximum(vscale(f) .* eps()))

    # Test for evaluating array-valued trigtech objects at matrix arguments if
    # the operation makes sense.
    f = make(TrigTech, x -> [sin(pi * x), cos(pi * x), exp(im * pi * x)], nothing, pref)
    x2 = [-1 0 1; 0.25 0.5 0.75]
    fx = feval(f, x2)
    f_exact = [0 0 0 -1 1 -1 exp(-im * pi) 1 exp(im * pi)
               [1 sqrt(2) 1 1 0 -1] / sqrt(2) exp.(im * pi .* [0.25 0.5 0.75])]
    @test all(abs.(fx - f_exact) .< 10 * maximum(vscale(f) .* eps()))

    # Even expansion of an array-valued complex trigtech evaluated at scalar
    # argument.  (Uses the chebfun constructor with 'trig' and 'trunc'.)
    @testset "chebfun trig trunc" begin
        f_exact = t -> [exp(pi * im * t), exp(2 * pi * im * t)]
        f = chebfun(f_exact, "trig", "trunc", 4)
        t = 1 / 2
        @test norm(vec(f(t)) - f_exact(t), Inf) < 10 * maximum(vscale(f)) * eps()
    end

    # Check constant complex trigtech evaluated at multiple values
    @testset "chebfun trig constant" begin
        f = chebfun(1 + im, "trig")
        out = f([0.3 0.4])
        @test norm(vec(out) - [1 + im, 1 + im], Inf) < maximum(vscale(f)) * eps()
    end
end

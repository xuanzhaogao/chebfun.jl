# Port of tests/chebfun/test_interp1.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random

@testset "chebfun/interp1" begin
    ## Linear interpolation:
    # Test a scalar function:
    seedRNG(6178)
    x = collect(0.0:10)
    y = sin.(x)
    f = chebfun_interp1(x, y, "linear")
    tol = 10 * eps()
    @test norm(feval(f, x) - y) < tol
    @test length(f.funs) == 10
    @test length(f) == 20

    # Test an array-valued function:
    x = collect(0.0:10)
    y = [sin.(x) cos.(x)]
    f = chebfun_interp1(x, y, "linear")
    tol = 10 * eps()
    @test opnorm(feval(f, x) - y) < tol
    @test length(f.funs) == 10
    @test length(f) == 20

    # Test a different domain:
    dom = [0.01, 10.01]
    x = collect(0.0:10)
    y = [sin.(x) cos.(x)]
    f = chebfun_interp1(x, y, "linear", dom)
    err = opnorm(feval(f, x[2:end-1]) - y[2:end-1, :])
    tol = 10 * eps()
    @test all(f.domain .== [dom[1]; 1:10; dom[2]])
    @test err < tol
    @test length(f.funs) == 11
    @test length(f) == 22

    ## Polynomial interpolation:
    # Test an scalar-valued function:
    x = collect(0.0:10)
    y = sin.(x)
    f = chebfun_interp1(x, y)
    tol = 100 * eps()
    @test norm(feval(f, x) - y) < tol
    @test length(f.funs) == 1
    @test length(f) == length(x)

    # Test an array-valued function:
    x = collect(0.0:10)
    y = [sin.(x) cos.(x)]
    f = chebfun_interp1(x, y)
    tol = 100 * eps()
    @test opnorm(feval(f, x) - y) < tol
    @test length(f.funs) == 1
    @test length(f) == length(x)

    # Test a different domain:
    dom = [0.01, 10.01]
    f = chebfun_interp1(x, y, dom)
    tol = 100 * eps()
    @test opnorm(feval(f, x) - y) < tol
    @test length(f.funs) == 1
    @test length(f) == length(x)
    @test all(f.domain .== dom)

    ## Check that things work for row vector input.
    x = collect(0.0:10)
    y = sin.(x)
    f1 = chebfun_interp1(permutedims(x), y, "linear")
    f2 = chebfun_interp1(x, permutedims(y), "linear")
    f3 = chebfun_interp1(permutedims(x), permutedims(y), "linear")
    @test (norm(feval(f1, x) - y) < 10 * vscale(f1) * eps()) &&
          (norm(feval(f2, x) - y) < 10 * vscale(f2) * eps()) &&
          (norm(feval(f3, x) - y) < 10 * vscale(f3) * eps())

    # Test random points:
    # (MATLAB's draws x = rand(11,1) after seedRNG(6178): Julia's random
    # streams differ, and test 25 below is sensitive to the conditioning of
    # the random point set -- MATLAB itself only passes with its own draws,
    # error 1.6e-14 vs tol 2.2e-14.)
    x = [0.64354474641712045, 0.42100588034220887, 0.13268553691753204, 0.6642418642671637,
         0.52705115008193038, 0.50330480166017633, 0.29538799411276839, 0.25901997892562811,
         0.24447482673324195, 0.95514633969639884, 0.066274177915399357]
    y = sin.(x)
    f = chebfun_interp1(x, y, "linear")
    tol = 10 * eps()
    @test norm(feval(f, x) - y) < tol
    @test length(f.funs) == 10
    @test length(f) == 20

    # Test a chebfun
    x = chebfun(x -> x, [0, 1])
    y = exp(x)
    # (MATLAB's second draw x = rand(11,1), see above.)
    x = [0.01706899050849886, 0.14037896433780983, 0.0047502696323256099, 0.94382452213855161,
         0.87274978230126476, 0.96220362879970223, 0.1041408518088166, 0.13577979093373949,
         0.54869040228632115, 0.60252542469361148, 0.76160929907828201]
    f = chebfun_interp1(x, y, "poly", [0, 1])
    tol = 100 * eps()
    @test norm(f(x) - y(x), Inf) < tol

    ## Test trigonometric interpolation:
    x = collect(0.0:10)
    y = cos.(pi .* x)
    f = chebfun_interp1(x, y, "trig")
    tol = 100 * eps()
    @test norm(feval(f, x[2:end-1]) - y[2:end-1]) < tol &&
          norm(feval(f, x[1]) - (y[1] + y[end]) / 2) < tol
    @test length(f.funs) == 1
    @test length(f) == length(x) - 1

    # Test an array-valued function:
    x = collect(0.0:10)
    y = [exp.(sin.(x)) cos.(pi .* x)]
    f = chebfun_interp1(x, y, "trig", [0, 11])
    tol = 100 * eps()
    @test opnorm(feval(f, x) - y) < tol
    @test length(f.funs) == 1
    @test length(f) == length(x)

    # Test a different domain:
    dom = [-0.01, 10.01]
    f = chebfun_interp1(x, y, dom)
    tol = 1e3 * eps()
    @test opnorm(feval(f, x) - y) < tol
    @test length(f.funs) == 1
    @test length(f) == length(x)
    @test all(f.domain .== dom)
end

# Port of tests/chebfun/test_interp1.m
using Chebfun, Test, LinearAlgebra, Random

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
    x = rand(11)
    y = sin.(x)
    f = chebfun_interp1(x, y, "linear")
    tol = 10 * eps()
    @test norm(feval(f, x) - y) < tol
    @test length(f.funs) == 10
    @test length(f) == 20

    # Test a chebfun
    x = chebfun(x -> x, [0, 1])
    y = exp(x)
    x = rand(11)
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

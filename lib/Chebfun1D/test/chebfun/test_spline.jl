# Port of tests/chebfun/test_spline.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/spline" begin
    # Test a scalar function:
    x = collect(0.0:10)
    y = sin.(x)
    f = chebfun_spline(x, y)
    tol = 10 * eps()
    @test norm(feval(f, x) - y) < tol
    @test length(f.funs) == 10
    @test length(f) == 40

    # Test an array-valued function:
    x = collect(0.0:10)
    y = [sin.(x) cos.(x)]
    f = chebfun_spline(x, y)
    tol = 10 * eps()
    @test opnorm(feval(f, x) - y) < tol
    @test length(f.funs) == 10
    @test length(f) == 40

    # Test an end-slope condition:
    x = collect(0.0:10)
    y = [sin.(x) cos.(x)]
    y = [0 0; y; 0 0]
    f = chebfun_spline(x, y)
    tol = 10 * eps()
    @test opnorm(feval(f, x) - y[2:end-1, :]) < tol
    @test length(f.funs) == 10
    @test length(f) == 40
    @test true
    # (MATLAB: pass(10) = norm(feval(diff(f), [-1;1]), inf) < tol is disabled.)

    # Test a different domain:
    dom = [0.01, 10.01]
    x = collect(0.0:10)
    y = [sin.(x) cos.(x)]
    f = chebfun_spline(x, y, dom)
    tol = 10 * eps()
    @test all(f.domain .== [dom[1]; 1:10; dom[2]])
    @test opnorm(feval(f, x[2:end]) - y[2:end, :]) < tol
    @test length(f.funs) == 11
    @test length(f) == 44
end

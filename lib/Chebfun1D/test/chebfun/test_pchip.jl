# Port of tests/chebfun/test_pchip.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/pchip" begin
    # Test a scalar function:
    x = collect(0.0:10)
    y = sin.(x)
    f = chebfun_pchip(x, y)
    tol = 10 * eps()
    @test norm(feval(f, x) - y) < tol
    @test length(f.funs) == 10
    @test length(f) == 40

    # Test an array-valued function:
    x = collect(0.0:10)
    y = [sin.(x) cos.(x)]
    f = chebfun_pchip(x, y)
    tol = 10 * eps()
    @test opnorm(feval(f, x) - y) < tol
    @test length(f.funs) == 10
    @test length(f) == 40

    # Test a different domain:
    dom = [0.01, 10.01]
    x = collect(0.0:10)
    y = [sin.(x) cos.(x)]
    f = chebfun_pchip(x, y, dom)
    tol = 10 * eps()
    @test all(f.domain .== [dom[1]; 1:10; dom[2]])
    @test opnorm(feval(f, x[2:end]) - y[2:end, :]) < tol
    @test length(f.funs) == 11
    @test length(f) == 44

    # Test the example from the m-file:
    x = collect(-3.0:3)
    y = [-1, -1, -1, 0, 1, 1, 1]
    f = chebfun_pchip(x, y)
    tol = 10 * eps()
    @test norm(feval(f, x) - y) < tol
    @test length(f.funs) == 6
end

# Port of tests/domain/test_poly.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "domain/poly" begin
    pref = chebfunpref()

    ## Test POLY on [-1 1]:

    x = 0
    f = poly(x, domain([-1 1]))
    err = feval(f, x)
    @test err < 100 * eps() * vscale(f)

    x = 0.1
    f = poly(x, domain([-1 1]))
    err = feval(f, x)
    @test length(f) == 2 && err < 100 * eps() * vscale(f)

    x = [-0.1 0.1]
    f = poly(x, domain([-1 1]))
    err = norm(feval(f, x))
    @test length(f) == 3 && err < 100 * eps() * vscale(f)

    # (MATLAB f(x(:,k), k) -> evaluate column k of f at x(:,k).)
    x = [-0.1 0.1; -0.5 0.9]
    f = poly(x, domain([-1 1]))
    err = opnorm([feval(extractColumns(f, 1), x[:, 1]) feval(extractColumns(f, 2), x[:, 2])])
    @test length(f) == 3 && size(f, 2) == 2 && err < 100 * eps() * vscale(f)

    x = [-0.1 0.1; -0.5 0.9]
    f = poly(x, domain([-1 2]))
    err = opnorm([feval(extractColumns(f, 1), x[:, 1]) feval(extractColumns(f, 2), x[:, 2])])
    @test length(f) == 3 && size(f, 2) == 2 && err < 100 * eps() * vscale(f)
end

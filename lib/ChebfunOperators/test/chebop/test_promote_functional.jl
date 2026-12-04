# Port of tests/chebop/test_promote_functional.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/promote_functional" begin
    # Test operator + functional and operator*functional.

    tol = 1e-10

    ##
    N = chebop(u -> diff(u, 2) + sum(u))
    N.lbc = 0
    N.rbc = 0
    u = N \ 1
    @test norm(N(u) - 1, Inf) < tol

    ##
    N = chebop(u -> diff(u, 2) + u .* sum(u))
    N.lbc = 0
    N.rbc = 0
    u = N \ 1
    @test norm(N(u) - 1, Inf) < tol

    ##
    N = chebop((x, u, v) -> [diff(u); diff(v)])
    N.bc = (x, u, v) -> [u(0) - 1; u(0) .* v(0.5)]
    N.init = [1; 0]
    @test size(matrix(linearize(N), 3), 1) == 8
    u = N \ 1
    @test norm(N(u) - 1, Inf) < tol

    ##

    N = chebop((x, u, v) -> [diff(u); diff(v) + v .* sum(u) + u(0.3)])
    N.bc = (x, u, v) -> [u(0) - 1; u(0) .* v(0.5)]
    @test size(matrix(linearize(N), 3), 1) == 8
    u = N \ 1
    @test norm(N(u) - 1, Inf) < tol

    ## Periodic (with values):

    N = chebop(u -> diff(u, 2) + sum(u))
    N.bc = "periodic"
    rhs = chebfun(x -> cos(pi * x))
    u = N \ rhs
    @test norm(N(u) - rhs, Inf) < tol
    @test get(u.funs[1], "tech") === TrigTech

    ## Periodic (with coeffs):

    N = chebop(u -> diff(u, 2) + sum(u))
    N.bc = "periodic"
    rhs = chebfun(x -> cos(pi * x))
    pref = cheboppref()
    pref.discretization = "coeffs"
    u = solvebvp(N, rhs, pref)
    @test norm(N(u) - rhs, Inf) < tol
    @test get(u.funs[1], "tech") === TrigTech
end

# Port of tests/chebop2/test_transport.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
@testset "chebop2/transport" begin
    # Testing the transport equation on rectangular domains.
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps

    ## Simple example of a transport equation.
    d = [-1, 1, 0, 1]
    exact = chebfun2((x, t) -> exp(-x) * exp(t), d)
    N = chebop2(u -> diffy(u, 1) + diffx(u, 1), d)
    N.dbc = x -> exp(-x)
    N.lbc = t -> exp(1) * exp(t)
    u = N \ 0
    @test norm(u - exact) < 2 * tol

    ## Simple example on square domain.
    d = [0, 1, 0, 1]
    exact = chebfun2((x, t) -> exp(-x) * exp(t), d)
    N = chebop2(u -> diffy(u, 1) + diffx(u, 1), d)
    N.dbc = x -> exp(-x)
    N.lbc = t -> exp(t)
    u = N \ 0
    @test norm(u - exact) < tol

    ## Simple example on square domain.
    d = [-1, 1, 0, 1]
    exact = chebfun2((x, t) -> exp(-x) * exp(t) + exp(-0.5 * x) * exp(0.5 * t), d)
    N = chebop2(u -> diffy(u, 1) + diffx(u, 1), d)
    N.dbc = x -> exp(-x) + exp(-0.5 * x)
    N.lbc = t -> exp(1) * exp(t) + exp(0.5) * exp(0.5 * t)
    u = N \ 0
    @test norm(u - exact) < 5 * tol

    ## Transport equation with different transport parameter.
    d = [-pi, pi, 0, 1]
    exact = chebfun2((x, t) -> exp(x) * exp(-5 * t), d)
    N = chebop2(u -> diffy(u, 1) + 5 * diffx(u, 1), d)
    N.dbc = x -> exp(x)
    N.lbc = t -> exp(-pi) * exp(-5 * t)
    u = N \ 0
    @test norm(u - exact) < 10 * tol

    ## Transport equation with different transport parameter, and large
    # time length
    d = [-pi, pi, 0, 100]
    exact = chebfun2((x, t) -> exp(x) * exp(-t / 10), d)
    N = chebop2(u -> diffy(u, 1) + 0.1 * diffx(u, 1), d)
    N.dbc = x -> exp(x)
    N.lbc = t -> exp(-pi) * exp(-t / 10)
    u = N \ 0
    @test norm(u - exact) < 1e4 * tol
end

# Port of tests/chebop2/test_schrodinger.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: msqrt
@testset "chebop2/schrodinger" begin
    # Check constant coefficient schrodinger equation.
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps

    # w > V
    V = 1   # potential function
    w = 2   # frequency
    k = msqrt(w - V) # wave number by dispersion relation
    d = [-10, 10, 0, 1]
    exact = chebfun2((x, t) -> exp(im * (k * x - w * t)), d)
    N = chebop2(u -> im * diff(u, 1, 1) + diff(u, 2, 2) - V * u, d)
    N.lbc = exact(d[1], :); N.rbc = exact(d[2], :)
    N.dbc = exact(:, d[3])
    u = N \ 0

    @test norm(u - exact) < 10 * tol

    # Superposition
    # w > V
    V = 1   # potential function
    w = 2   # frequency
    k = msqrt(w - V) # wave number by dispersion relation
    d = [-10, 10, 0, 1]
    exact = chebfun2((x, t) -> exp(im * (k * x - w * t)) + exp(im * (-k * x - w * t)), d)
    N = chebop2(u -> im * diff(u, 1, 1) + diff(u, 2, 2) - V * u, d)
    N.lbc = exact(d[1], :); N.rbc = exact(d[2], :)
    N.dbc = exact(:, d[3])
    u = N \ 0

    @test norm(u - exact) < 10 * tol

    # w < V
    V = 2   # potential function
    w = 1   # frequency
    k = msqrt(w - V) # wave number by dispersion relation
    d = [-1, 1, 0, 1]
    exact = chebfun2((x, t) -> exp(im * (k * x - w * t)), d)
    N = chebop2(u -> im * diff(u, 1, 1) + diff(u, 2, 2) - V * u, d)
    N.lbc = exact(d[1], :); N.rbc = exact(d[2], :)
    N.dbc = exact(:, d[3])
    u = N \ 0

    @test norm(u - exact) < tol
end

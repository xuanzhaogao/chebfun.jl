# Port of tests/chebop2/test_linearKDV.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
@testset "chebop2/linearKDV" begin
    # Check that we can solve linear KDV equations.
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps

    # Simple example.
    d = [-1, 1, 0, 1]
    exact = chebfun2((x, t) -> exp(-t) * exp(x), d)

    N = chebop2(u -> diffy(u) + diffx(u, 3), d)
    N.dbc = x -> exp(x)
    N.rbc = (t, u) -> [u - exp(-t) * exp(1); diff(u) - exp(-t) * exp(1)]
    N.lbc = t -> exp(-t) * exp(-1)
    u = N \ 0

    @test norm(u - exact) < tol

    # Another simple example.
    N = chebop2(u -> diffy(u) + diffx(u, 3), d)
    N.dbc = x -> exp(x)
    N.rbc = (t, u) -> [u - exp(-t) * exp(1); diff(u) - exp(-t) * exp(1)]
    N.lbc = (t, u) -> diff(u) - exp(-t) * exp(-1)
    u = N \ 0

    @test norm(u - exact) < 2 * tol

    # Different boundary conditions.
    N = chebop2(u -> diffy(u) + diffx(u, 3), d)
    N.dbc = x -> exp(x)
    N.rbc = (t, u) -> [u - exp(-t) * exp(1); diff(u, 2) - exp(-t) * exp(1)]
    N.lbc = (t, u) -> diff(u) - exp(-t) * exp(-1)
    u = N \ 0

    @test norm(u - exact) < 300 * tol

    # Different boundary conditions.
    N = chebop2(u -> diffy(u) + diffx(u, 3), d)
    N.dbc = x -> exp(x)
    N.rbc = (t, u) -> [u - exp(-t) * exp(1); diff(u, 2) - exp(-t) * exp(1)]
    N.lbc = (t, u) -> u - exp(-t) * exp(-1)
    u = N \ 0

    @test norm(u - exact) < 100 * tol
end

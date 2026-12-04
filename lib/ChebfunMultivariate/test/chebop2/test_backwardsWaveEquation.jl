# Port of tests/chebop2/test_backwardsWaveEquation.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
@testset "chebop2/backwardsWaveEquation" begin
    # Check that the backwards wave equation is working.
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps

    d = [-pi, pi, 0, 1]
    exact = chebfun2((x, t) -> sin(x + t), d)
    N = chebop2(u -> diff(u, 2, 1) - diff(u, 2, 2), d)
    N.lbc = t -> sin(-pi + t)
    N.rbc = t -> sin(pi + t)
    N.ubc = (x, u) -> [u - sin(x + 1); diff(u) - cos(x + 1)]
    u = N \ 0
    @test norm(u - exact) < 10 * tol
end

# Port of tests/chebop2/test_univariate.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
@testset "chebop2/univariate" begin
    # Rank-1 PDEs can be solved by univariate spectral methods.  Do the
    # results match.
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps

    # Simple example in y-variable.
    N = chebop2(u -> diff(u, 2, 1) + u); N.dbc = 1; N.ubc = 1; u = N \ 0
    @test length(u) == 1
    L = chebop(u -> diff(u, 2) + u); L.lbc = 1; L.rbc = 1; v = L \ 0
    @test norm(u(0, :) - v) < tol

    # Simple example in x-variable.
    N = chebop2(u -> diff(u, 2, 2) + u); N.lbc = 1; N.rbc = 1; u = N \ 0
    @test length(u) == 1
    L = chebop(u -> diff(u, 2) + u); L.lbc = 1; L.rbc = 1; v = L \ 0
    @test norm(u(:, 0) - transpose(v)) < tol
end

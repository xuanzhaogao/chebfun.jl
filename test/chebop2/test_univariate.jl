# Port of tests/chebop2/test_univariate.m
using Chebfun, Test, LinearAlgebra, Random
@testset "chebop2/univariate" begin
    # Rank-1 PDEs can be solved by univariate spectral methods.  Do the
    # results match.
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    have_chebop = isdefined(Chebfun, :chebop) && isdefined(Chebfun, :linearize)

    # Simple example in y-variable.
    N = chebop2(u -> diff(u, 2, 1) + u); N.dbc = 1; N.ubc = 1; u = N \ 0
    @test length(u) == 1
    if have_chebop
        L = chebop(u -> diff(u, 2) + u); L.lbc = 1; L.rbc = 1; v = L \ 0
        @test norm(u(0, :) - v) < tol
    else
        @test_broken false   # needs chebop: chebop(u -> diff(u,2) + u) \ 0
    end

    # Simple example in x-variable.
    N = chebop2(u -> diff(u, 2, 2) + u); N.lbc = 1; N.rbc = 1; u = N \ 0
    @test length(u) == 1
    if have_chebop
        L = chebop(u -> diff(u, 2) + u); L.lbc = 1; L.rbc = 1; v = L \ 0
        @test norm(u(:, 0) - transpose(v)) < tol
    else
        @test_broken false   # needs chebop: chebop(u -> diff(u,2) + u) \ 0
    end
end

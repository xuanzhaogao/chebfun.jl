# Port of tests/chebop2/test_backwardsWaveEquation.m
using Chebfun, Test, LinearAlgebra, Random
@testset "chebop2/backwardsWaveEquation" begin
    # Check that the backwards wave equation is working.
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    have_chebop = isdefined(Chebfun, :chebop) && isdefined(Chebfun, :linearize)

    if have_chebop
        d = [-pi, pi, 0, 1]
        exact = chebfun2((x, t) -> sin(x + t), d)
        N = chebop2(u -> diff(u, 2, 1) - diff(u, 2, 2), d)
        N.lbc = t -> sin(-pi + t)
        N.rbc = t -> sin(pi + t)
        N.ubc = (x, u) -> [u - sin(x + 1); diff(u) - cos(x + 1)]
        u = N \ 0
        @test norm(u - exact) < 10 * tol
    else
        @test_broken false   # needs chebop: linearize(chebop(bc, dom)) for N.ubc = (x, u) -> [...]
    end
end

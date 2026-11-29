# Port of tests/chebop2/test_squarewaveequation.m
using Chebfun, Test, LinearAlgebra, Random
@testset "chebop2/squarewaveequation" begin
    # Testing wave equation on a square domain.
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    have_chebop = isdefined(Chebfun, :chebop) && isdefined(Chebfun, :linearize)

    if have_chebop
        # First example.
        d = [0, 10, 0, 10]
        exact = chebfun2((x, t) -> sin(x + t) + sin(x - t), d)
        N = chebop2(u -> diff(u, 2, 1) - diff(u, 2, 2), d)
        N.lbc = t -> sin(t) + sin(-t)
        N.rbc = t -> sin(10 + t) + sin(10 - t)
        N.dbc = (x, u) -> [u - 2 * sin(x); diff(u)]
        u = N \ 0

        @test norm(u - exact) < 150 * tol

        d = [0, 1, 0, 1]
        exact = chebfun2((x, t) -> sin(x + t) + cos(x - t), d)
        N = chebop2(u -> diff(u, 2, 1) - diff(u, 2, 2), d)
        N.lbc = t -> sin(t) + cos(-t)
        N.rbc = t -> sin(1 + t) + cos(1 - t)
        N.dbc = (x, u) -> [u - sin(x) - cos(x); diff(u) - cos(x) - sin(x)]
        u = N \ 0

        @test norm(u - exact) < tol

        d = [0, pi, 0, pi]
        exact = chebfun2((x, t) -> sin(x + t), d)
        N = chebop2(u -> diff(u, 2, 1) - diff(u, 2, 2), d)
        N.lbc = t -> sin(t)
        N.rbc = t -> sin(pi + t)
        N.dbc = (x, u) -> [u - sin(x); diff(u) - cos(x)]
        u = N \ 0

        @test norm(u - exact) < 5 * tol
    else
        # needs chebop: linearize(chebop(bc, dom)) for N.dbc = (x, u) -> [...]
        for k in 1:3
            @test_broken false
        end
    end
end

# Port of tests/chebop2/test_waveequation.m
using Chebfun, Test, LinearAlgebra, Random
@testset "chebop2/waveequation" begin
    # Testing the wave equation on a non-square domain.  This tests if the
    # domain is being treated properly and if Neumann boundary conditions are
    # being dealt with correctly.
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    have_chebop = isdefined(Chebfun, :chebop) && isdefined(Chebfun, :linearize)

    if have_chebop
        ##  Standard wave equation on a non-square domain.
        d = [-pi, pi, 0, 1]
        exact = chebfun2((x, t) -> sin(x + t), d)
        N = chebop2(u -> diff(u, 2, 1) - diff(u, 2, 2), d)
        N.lbc = t -> sin(-pi + t)
        N.rbc = t -> sin(pi + t)
        N.dbc = (x, u) -> [u - sin(x); diff(u) - cos(x)]
        u = N \ 0
        @test norm(u - exact) < 5 * tol

        ## Another standard example on a non-square domain.
        d = [-pi, pi, 0, 1]
        exact = chebfun2((x, t) -> sin(x + t) + sin(x - t), d)
        N = chebop2(u -> diff(u, 2, 1) - diff(u, 2, 2), d)
        N.lbc = 0
        N.rbc = 0
        N.dbc = (x, u) -> [u - 2 * sin(x); diff(u)]
        u = N \ 0
        @test norm(u - exact) < 2 * tol

        ## An example with a different wave speed.
        d = [-2 * pi, 2 * pi, 0, 1]; c = 2
        exact = chebfun2((x, t) -> sin(x + c * t) + sin(x - c * t), d)
        N = chebop2(u -> diff(u, 2, 1) - c^2 * diff(u, 2, 2), d)
        N.lbc = 0
        N.rbc = 0
        N.dbc = (x, u) -> [u - 2 * sin(x); diff(u)]
        u = N \ 0
        @test norm(u - exact) < 50 * tol

        ## Higher wave speed.
        d = [-2 * pi, 2 * pi, 0, 1]; c = 30
        exact = chebfun2((x, t) -> sin(x + c * t), d)
        N = chebop2(u -> diff(u, 2, 1) - c^2 * diff(u, 2, 2), d)
        N.lbc = t -> sin(-2 * pi + c * t)
        N.rbc = t -> sin(2 * pi + c * t)
        N.dbc = (x, u) -> [u - sin(x); diff(u) - c * cos(x)]
        u = N \ 0
        @test norm(u - exact) < 7e3 * tol

        ## Working for non-zero starting time.
        d = [-2 * pi, 2 * pi, 1, 2]; c = 3
        exact = chebfun2((x, t) -> sin(x + c * t), d)
        N = chebop2(u -> diff(u, 2, 1) - c^2 * diff(u, 2, 2), d)
        N.lbc = t -> sin(-2 * pi + c * t)
        N.rbc = t -> sin(2 * pi + c * t)
        N.dbc = (x, u) -> [u - sin(c + x); diff(u) - c * cos(x + c)]
        u = N \ 0
        @test norm(u - exact) < 40 * tol
    else
        # needs chebop: linearize(chebop(bc, dom)) for N.dbc = (x, u) -> [...]
        for k in 1:5
            @test_broken false
        end
    end
end

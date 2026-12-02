# Port of tests/chebop2/test_neumann.m
using Chebfun, Test, LinearAlgebra, Random
@testset "chebop2/neumann" begin
    # Check that we can impose Neumann boundary conditions.
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    have_chebop = isdefined(Chebfun, :chebop) && isdefined(Chebfun, :linearize)

    if have_chebop
        d = [-2, 3, -1, 1]
        N = chebop2(u -> laplacian(u), d)
        N.lbc = y -> y
        N.rbc = y -> 2 * y
        N.ubc = x -> (x - d[1]) / (d[2] - d[1]) + 1
        N.dbc = (x, u) -> diff(u) - ((x - d[1]) / (d[2] - d[1]) + 1)

        u = N \ 0

        x = transpose(chebfun(t -> t, d[1:2]))
        uy = diff(u, 1, 1)
        @test norm(u(:, d[4]) - transpose(N.ubc)) < tol
        @test norm(u(d[2], :) - N.rbc) < tol
        @test norm(uy(:, d[3]) - ((x - d[1]) / (d[2] - d[1]) + 1)) < 5 * tol
        @test norm(u(d[1], :) - N.lbc) < tol
        @test norm(laplacian(u)) < 400 * tol

        # Nick Hale's example for Neumann conditions:
        N = chebop2(u -> laplacian(u), [0, 1, 0, 1])
        N.ubc = 0; N.rbc = 0; N.lbc = 0
        N.dbc = (x, u) -> diff(u) - sin(2 * pi * x)
        u = N \ 0
        dudx = diffy(u)
        bc = chebfun(x -> sin(2 * pi * x), [0, 1])
        @test norm(dudx(:, 0) - bc') < 10 * tol
    else
        # needs chebop: linearize(chebop(bc, dom)) for N.dbc = (x, u) -> diff(u) - ...
        for k in 1:6
            @test_broken false
        end
    end
end

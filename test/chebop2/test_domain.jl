# Port of tests/chebop2/test_domain.m
using Chebfun, Test, LinearAlgebra, Random
@testset "chebop2/domain" begin
    # Check that boundary conditions are being imposed correctly.
    prefs = chebfunpref()
    tol = 1e4 * prefs.techPrefs.chebfuneps
    have_chebop = isdefined(Chebfun, :chebop) && isdefined(Chebfun, :linearize)

    d = [-2, 2, -2, 2]
    N = chebop2(u -> diff(u, 2, 1) + diff(u, 2, 2), d)

    N.rbc = x -> (2 - x) * (2 + x)
    N.ubc = 0
    N.dbc = 0
    N.lbc = 0

    u = N \ 0

    @test norm(u(:, d[3]) - transpose(N.dbc)) < 10 * tol
    @test norm(u(:, d[4]) - transpose(N.ubc)) < tol
    @test norm(u(d[1], :) - N.lbc) < tol
    @test norm(u(d[2], :) - N.rbc) < tol

    d = [-pi, 2 * pi, -2, 5]
    N = chebop2(u -> diff(u, 2, 1) + diff(u, 2, 2), d)

    N.rbc = 0
    N.ubc = 0
    N.dbc = x -> (x + pi) * (x - 2 * pi)
    N.lbc = 0

    u = N \ 0

    @test norm(u(:, d[3]) - transpose(N.dbc)) < 3 * tol
    @test norm(u(:, d[4]) - transpose(N.ubc)) < 2 * tol
    @test norm(u(d[1], :) - N.lbc) < 10 * tol
    @test norm(u(d[2], :) - N.rbc) < 10 * tol

    # Harmonic solution to the Laplace equation
    N = chebop2(u -> diff(u, 2, 1) + diff(u, 2, 2), d)
    bdy = (x, y) -> real(exp(x + im * y))
    N.lbc = y -> bdy(d[1], y); N.rbc = y -> bdy(d[2], y)
    N.dbc = x -> bdy(x, d[3]); N.ubc = x -> bdy(x, d[4])
    u = N \ 0; exact = chebfun2(bdy, d)
    @test norm(exact - u) < 100 * tol

    # Check that Robin conditions are being dealt with correctly by AD:
    if have_chebop
        N = chebop2(u -> laplacian(u), [0, 1, 0, pi / 6])
        N.ubc = 0; N.rbc = 0; N.lbc = 0
        N.dbc = (x, u) -> u + 2.1 * diff(u) - sin(2 * pi * x)
        u = N \ 0
        dudx = u + 2.1 * diffy(u)
        bc = chebfun(x -> sin(2 * pi * x), [0, 1])
        @test norm(dudx(:, 0) - bc') < 10 * tol
    else
        @test_broken false   # needs chebop: linearize(chebop(bc, dom)) for the Robin condition (x, u) -> u + 2.1*diff(u) - sin(2*pi*x)
    end
end

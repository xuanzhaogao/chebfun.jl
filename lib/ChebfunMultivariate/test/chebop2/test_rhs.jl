# Port of tests/chebop2/test_rhs.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
@testset "chebop2/rhs" begin
    # Check that non-zero righthand forcing terms are being dealt with
    # correctly.
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps

    d = [0, pi, 0, pi]
    N = chebop2(u -> laplacian(u), d)
    N.lbc = 0
    N.rbc = y -> pi * y^3 / 6
    N.dbc = 0
    N.ubc = x -> x * pi^3 / 6 + sin(x) * sinh(pi)

    rhs = chebfun2((x, y) -> x * y, d)

    u = N \ rhs

    exact = chebfun2((x, y) -> x * y^3 / 6 + sin(x) * sinh(y), d)

    @test norm(u - exact) < 10 * tol

    d = [0, pi, 0, pi]
    N = chebop2(u -> laplacian(u), d)
    N.lbc = 0
    N.rbc = y -> pi^4 * y / 12 + sinh(pi) * (cos(y) + sin(y))
    N.dbc = x -> sinh(x)
    N.ubc = x -> pi * x^4 / 12 - sinh(x)

    rhs = chebfun2((x, y) -> x^2 * y, d)

    u = N \ rhs

    exact = chebfun2((x, y) -> x^4 * y / 12 + sinh(x) * (cos(y) + sin(y)), d)

    @test norm(u - exact) < 10 * tol

    # right hand side when we are on a rectangular domain.
    # real part of analytic plus forcing term
    d = [0, pi, 0, 1]
    exact = chebfun2((x, y) -> real(exp(x + im * y)) + x^3 * y^3, d)
    N = chebop2(u -> laplacian(u), d)
    N.lbc = exact(d[1], :)
    N.rbc = exact(d[2], :)
    N.dbc = exact(:, d[3])
    N.ubc = exact(:, d[4])

    u = N \ chebfun2((x, y) -> 6 * x * y^3 + 6 * y * x^3, d)

    @test norm(u - exact) < 10 * tol
end

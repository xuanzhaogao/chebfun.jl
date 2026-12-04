# Port of tests/chebop2/test_helmholtz.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: mnorm
using ChebfunMultivariate: _sa_meshgrid as meshgrid
@testset "chebop2/helmholtz" begin
    # Check that the solver works for Helmholtz equation
    pref = chebfunpref()
    tol = pref.cheb2Prefs.chebfun2eps

    # on [-1,1]x[-1,1]:
    mu1 = 3 / pi; mu2 = pi / 6; lam = mu1^2 + mu2^2
    N = chebop2(u -> laplacian(u) + lam * u)
    xbc = x -> cos(mu1 * x) + sin(mu1 * x)
    ybc = y -> cos(mu2 * y) + sin(mu2 * y)

    N.lbc = y -> xbc(-1) * ybc(y)
    N.rbc = y -> xbc(1) * ybc(y)
    N.ubc = x -> xbc(x) * ybc(1)
    N.dbc = x -> xbc(x) * ybc(-1)

    u = N \ 0
    exact = chebfun2((x, y) -> xbc(x) * ybc(y))

    @test norm(u - exact) < 100 * tol

    # on rectangular domain
    function rect(mu1, mu2, d)
        lam = mu1^2 + mu2^2
        N = chebop2(u -> laplacian(u) + lam * u, d)
        xbc = x -> cos(mu1 * x) + sin(mu1 * x)
        ybc = y -> cos(mu2 * y) + sin(mu2 * y)

        N.lbc = y -> xbc(d[1]) * ybc(y)
        N.rbc = y -> xbc(d[2]) * ybc(y)
        N.dbc = x -> xbc(x) * ybc(d[3])
        N.ubc = x -> xbc(x) * ybc(d[4])

        u = N \ 0
        exact = chebfun2((x, y) -> xbc(x) * ybc(y), d)
        return u, exact
    end
    d = [-2, 3, -1 / 10, 3]
    u, exact = rect(1, 2, d)
    @test norm(u - exact) < 3000 * tol

    # High frequency on rectangular domain
    u, exact = rect(12, 10, d)
    x = chebpts(100, d[1:2])
    y = chebpts(100, d[3:4])
    xx, yy = meshgrid(x, y)
    @test mnorm(u(xx, yy) - exact(xx, yy), Inf) < 1e9 * tol

    # Higher frequency on rectangular domain
    u, exact = rect(12, 50, d)
    x = chebpts(100, d[1:2])
    y = chebpts(100, d[3:4])
    xx, yy = meshgrid(x, y)
    @test mnorm(u(xx, yy) - exact(xx, yy), Inf) < 1e9 * tol
end

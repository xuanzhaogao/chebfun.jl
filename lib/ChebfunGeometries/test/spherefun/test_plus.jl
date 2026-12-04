# Port of tests/spherefun/test_plus.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: mexp
@testset "spherefun/plus" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    Random.seed!(1)

    f1 = (x, y, z) -> sin(pi * x * y)  # Strictly even/pi-periodic
    f2 = (x, y, z) -> sin(pi * x * z)  # Strictly odd/anti-periodic
    g1 = spherefun(f1)
    g2 = spherefun(f2)
    gplus = g1 + g2
    fplus = (lam, th) -> spherefun_sphf2cartf((x, y, z) -> f1(x, y, z) + f2(x, y, z), lam, th, 0)
    lambda = rand()
    theta = rand()
    @test abs(feval(gplus, theta, lambda) - fplus(theta, lambda)) < tol

    f1 = (lam, th) -> mexp(cos(lam - 1) * sin(th) * cos(th))     # Mixed symmetric terms
    f2 = (lam, th) -> mexp(sin(lam - 0.35) * sin(th) * cos(th))  # Mixed symmetric terms
    g1 = spherefun(f1)
    g2 = spherefun(f2)
    gplus = g1 + g2
    fplus = (lam, th) -> f1(lam, th) + f2(lam, th)
    lambda = rand()
    theta = rand()
    @test abs(feval(gplus, theta, lambda) - fplus(theta, lambda)) < tol

    # Check that compression is working:
    f = spherefun((x, y, z) -> x^2 + y^2 + z^2)
    r = rank(f)
    g = f
    for k in 1:10
        g = g + f
    end
    @test norm(g - 11 * f, Inf) < vscale(g) * tol
    @test (rank(g) - r) == 0

    # Check that f + f = 2f:
    f = spherefun((x, y, z) -> sin(x * y * z))
    g = 2 * f
    @test norm(g - f - f, Inf) < tol

    # Check the pole bookkeeping:
    f = spherefun((x, y, z) -> z)
    g = spherefun((x, y, z) -> z^3)
    h = f - g
    @test h.nonZeroPoles == 0

    f = spherefun((x, y, z) -> z * (1 - z^2))
    g = spherefun((x, y, z) -> z)
    h = f + g
    @test h.nonZeroPoles == 1
    h = g + f
    @test h.nonZeroPoles == 1
end

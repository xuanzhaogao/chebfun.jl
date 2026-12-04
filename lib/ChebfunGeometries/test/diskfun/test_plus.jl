# Port of tests/diskfun/test_plus.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "diskfun/plus" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    Random.seed!(3)
    f1 = (x, y) -> sin(pi * x * y)  # Strictly even/pi-periodic
    f2 = (x, y) -> sin(pi * x)  # Strictly odd/anti-periodic
    g1 = diskfun(f1)
    g2 = diskfun(f2)
    gplus = g1 + g2
    fplus = (t, r) -> diskfun_pol2cartf((x, y) -> f1(x, y) + f2(x, y), t, r)
    t = pi * (2 * rand() - 1)
    r = rand()
    @test abs(feval(gplus, t, r, "polar") - fplus(t, r)) < tol
    f1 = (x, y) -> sin(pi * x * y) + sin(pi * x)   # Mixed symmetric terms
    f2 = (x, y) -> sin(pi * (x - 0.35) * (y - 2.3)) + sin(pi * (x - 0.35))  # Mixed symmetric terms
    g1 = diskfun(f1)
    g2 = diskfun(f2)
    gplus = g1 + g2
    fplus = (t, r) -> diskfun_pol2cartf((x, y) -> f1(x, y) + f2(x, y), t, r)
    t = pi * (2 * rand() - 1)
    r = rand()
    @test abs(feval(gplus, t, r, "polar") - fplus(t, r)) < tol
    # Check that compression is working:
    f = diskfun((x, y) -> x^2 + y^2)
    r = rank(f)
    g = f
    for k in 1:10
        g = g + f
    end
    @test norm(g - 11 * f, Inf) < vscale(g) * tol
    @test (rank(g) - r) == 0
    # Check what happens with cancellation errors:
    f = diskfun((x, y) -> sin(x * y))
    g = 2 * f
    @test norm(g - f - f, Inf) < tol
    # Check for the case where f and g are non-zero at the poles bug
    # f+g is zero at the poles.
    f = diskfun((x, y) -> x + 1)
    g = diskfun((x, y) -> cos(y))
    h = f - g
    @test h.nonZeroPoles == 0
    # Check for the case where f non-zero at the poles but g is zero at the
    # poles.
    f = diskfun((x, y) -> cos(x))
    g = diskfun((x, y) -> sin(y))
    h = f + g
    @test h.nonZeroPoles == 1
    h = g + f
    @test h.nonZeroPoles == 1
end

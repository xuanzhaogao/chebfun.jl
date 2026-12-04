# Port of tests/diskfun/test_integral2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test
using ChebfunCore: mpower
@testset "diskfun/integral2" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    # test empty
    @test integral2(diskfun()) == 0
    f = (x, y) -> 1 + x + y
    g = diskfun(f)
    exact_int = pi
    @test abs(integral2(g) - exact_int) < tol
    # simple test to integrate a portion of the disk
    exact_int = pi / 4 + (7 / 24) * sqrt(3)
    @test abs(integral2(g, -pi / 3, pi / 3, 0.5, 1) - exact_int) < tol
    f = (x, y) -> 10 * exp(-x * y) + 12 * mpower(x, 5) * cos(2 * y) - 10 / (1 + exp(x - 0.3))
    g = diskfun(f)
    true_int = 14.16225689953454
    @test abs(integral2(g) - true_int) < tol
end

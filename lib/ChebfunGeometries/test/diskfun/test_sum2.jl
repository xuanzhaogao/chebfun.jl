# Port of tests/diskfun/test_sum2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test
using ChebfunCore: mpower
@testset "diskfun/sum2" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = (x, y) -> 1 + x + y
    g = diskfun(f)
    exact_int = pi
    @test abs(sum2(g) - exact_int) < tol
    f = (x, y) -> 10 * exp(-x * y) + 12 * mpower(x, 5) * cos(2 * y) - 10 / (1 + exp(x - 0.3))
    g = diskfun(f)
    exact_int = 14.16225689953454
    @test abs(sum2(g) - exact_int) < tol
end

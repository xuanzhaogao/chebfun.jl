# Port of tests/diskfunv/test_vscale.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test
@testset "diskfunv/vscale" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps
    f = diskfunv((x, y) -> cos(x), (x, y) -> 2 * y)
    @test vscale(f) <= 2
end

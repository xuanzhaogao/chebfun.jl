# Port of tests/diskfunv/test_minandmax2est.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test
@testset "diskfunv/minandmax2est" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps
    F = diskfunv((x, y) -> x, (x, y) -> y)
    rangeF = minandmax2est(F)
    @test isSubset(rangeF, [-1, 1, -1, 1], tol)
end

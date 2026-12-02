# Port of tests/diskfun/test_minandmax2est.m
using Chebfun, Test
@testset "diskfun/minandmax2est" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    f = diskfun((x, y) -> x)
    mM = minandmax2est(f)
    @test isSubset(mM, [-1, 1], tol)
end

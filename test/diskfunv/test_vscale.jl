# Port of tests/diskfunv/test_vscale.m
using Chebfun, Test
@testset "diskfunv/vscale" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps
    f = diskfunv((x, y) -> cos(x), (x, y) -> 2 * y)
    @test vscale(f) <= 2
end

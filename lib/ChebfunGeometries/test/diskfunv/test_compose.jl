# Port of tests/diskfunv/test_compose.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfunv/compose" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps
    F = diskfunv((x, y) -> x, (x, y) -> y)
    g = chebfun2((x, y) -> x + y)
    h = compose(F, g)
    h_true = diskfun((x, y) -> x + y)
    @test norm(h - h_true) < tol
    G = chebfun2v((x, y) -> x + y, (x, y) -> x - y)
    H = compose(F, G)
    H_true = diskfunv((x, y) -> x + y, (x, y) -> x - y)
    @test norm(H - H_true) < tol
end

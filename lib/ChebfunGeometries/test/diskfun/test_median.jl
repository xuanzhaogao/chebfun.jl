# Port of tests/diskfun/test_median.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/median" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    g = diskfun()
    @test isempty(median(g))
    g = diskfun((x, y) -> 0 * x + 1)
    @test norm(median(g) - 1) < tol
end

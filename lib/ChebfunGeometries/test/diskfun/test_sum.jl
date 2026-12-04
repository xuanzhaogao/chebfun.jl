# Port of tests/diskfun/test_sum.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/sum" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    g = diskfun()
    @test isempty(sum(g))
    @test isempty(sum(g, 2))
    g = diskfun((x, y) -> 0 * x + 1)
    @test norm(sum(g) - 1 / 2) < tol    # test sum over angular vars
    @test norm(sum(g, 2) - 2 * pi) < tol # test sum over radial vars
end

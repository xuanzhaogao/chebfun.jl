# Port of tests/diskfun/test_mean.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/mean" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    g = diskfun()
    @test isempty(mean(g))
    g = diskfun((x, y) -> 0 * x + 1)
    @test norm(mean(g) - 0.5) < tol  # this direction includes measure on disk
    @test norm(mean(g, 2) - 1) < tol
    g = diskfun((t, r) -> r^2 * sin(2 * t), "polar")
    @test norm(mean(g) - chebfun(t -> 0.25 * sin(2 * t), [-pi, pi], "trig")) < tol
    @test norm(mean(g, 2)) < tol
    g = diskfun((x, y) -> exp(-10 * x^2 - 10 * y^2))
    @test abs(sum(sum(g)) - sum2(g)) < tol
end

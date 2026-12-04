# Port of tests/spherefun/test_svd.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/svd" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = spherefun((x, y, z) -> cos(x * y * z))
    s = svdvals(f)
    @test abs(norm(f)^2 - sum(s .^ 2)) < tol
    @test s[end] < tol
    g = 100 * f
    t = svdvals(g)
    @test norm(s - t / 100) < tol
end

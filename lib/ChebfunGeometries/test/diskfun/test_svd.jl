# Port of tests/diskfun/test_svd.m  (MATLAB s = svd(f) -> svdvals(f))
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/svd" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = diskfun((x, y) -> cos(x * y^2))
    s = svdvals(f)
    @test abs(norm(f)^2 - sum(s .^ 2)) < tol
    # Check resolved:
    @test s[end] < 1e1 * tol
    # Scale invariant:
    g = 100 * f
    t = svdvals(g)
    @test norm(s - t / 100) < tol
end

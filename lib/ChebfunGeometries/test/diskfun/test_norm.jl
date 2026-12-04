# Port of tests/diskfun/test_norm.m  (MATLAB s = svd(f) -> svdvals(f))
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/norm" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = diskfun((x, y) -> 1 + 0 * x)
    @test abs(sqrt(sum2(f)) - norm(f)) < tol
    f = diskfun((x, y) -> cos(x * y))
    s = svdvals(f)
    @test abs(sum(s .^ 2) - norm(f)^2) < tol
    f = diskfun((x, y) -> x + y)
    @test abs(norm(f, Inf) - sqrt(2)) < tol
end

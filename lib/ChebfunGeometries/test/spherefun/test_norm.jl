# Port of tests/spherefun/test_norm.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/norm" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = spherefun((x, y, z) -> 1 + 0 * x)
    @test abs(sqrt(sum2(f)) - norm(f)) < tol
    f = spherefun((x, y, z) -> cos(x * y * z))
    s = svdvals(f)
    @test abs(sum(s .^ 2) - norm(f)^2) < tol
    f = spherefun((x, y, z) -> x + y + z)
    @test abs(norm(f, Inf) - sqrt(3)) < tol
end

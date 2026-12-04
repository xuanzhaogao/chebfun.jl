# Port of tests/spherefun/test_times.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/times" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = spherefun((x, y, z) -> sin(x * y * z))
    @test norm(f .* f - f .^ 2, Inf) < tol
    z = spherefun((x, y, z) -> z)
    f = spherefun((x, y, z) -> (1 - z^2))
    g = z .* f
    @test g.nonZeroPoles == 0
    g = f .* z
    @test g.nonZeroPoles == 0
end

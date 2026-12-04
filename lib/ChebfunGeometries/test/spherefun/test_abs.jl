# Port of tests/spherefun/test_abs.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/abs" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = spherefun((x, y, z) -> -(x^2 + y^2 + z^2))
    @test norm(abs(f) + f, Inf) < tol
end

# Port of tests/diskfun/test_abs.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/abs" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = diskfun((x, y) -> -(x^2 + y^2))
    @test norm(abs(f) + f, Inf) < tol
end

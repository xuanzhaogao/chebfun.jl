# Port of tests/diskfunv/test_subsref.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfunv/subsref" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    # Test recursive subsref:
    f = diskfun((x, y) -> sin(10 * x * y))
    F = [f; f]
    G = F(1)
    exact = G.pivotValues
    @test norm(exact - F(1).pivotValues) < tol
end

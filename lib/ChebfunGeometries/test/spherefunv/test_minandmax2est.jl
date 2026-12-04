# Port of tests/spherefunv/test_minandmax2est.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/minandmax2est" begin
    # Test MINANDMAX2EST()
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    F = spherefunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    rangeF = minandmax2est(F)
    @test isSubset(rangeF, [-1, 1, -1, 1, -1, 1], tol)
end

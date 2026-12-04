# Port of tests/spherefun/test_minandmax2est.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/minandmax2est" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps
    f = spherefun((x, y, z) -> z)
    mM = minandmax2est(f)
    @test norm(mM - [-1, 1]) < tol
end

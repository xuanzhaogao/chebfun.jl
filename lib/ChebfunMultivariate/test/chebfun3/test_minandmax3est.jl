# Port of tests/chebfun3/test_minandmax3est.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/minandmax3est" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> x, [-2, 4, -1, 1, -1, 1])
    mM = minandmax3est(f)
    @test length(mM) == 2
    @test norm(mM - [-2, 4]) < tol
end

using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_minandmax2est.m
@testset "chebfun2/minandmax2est" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> x, [-3, 4, -1, 2])
    mM = minandmax2est(f)
    @test isSubset(mM, [-3, 4], tol)
end

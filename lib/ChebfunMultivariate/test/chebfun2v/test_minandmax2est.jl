# Port of tests/chebfun2v/test_minandmax2est.m
# Test MINANDMAX2EST()
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/minandmax2est" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps

    # Empty CHEBFUN2V:
    f = chebfun2v()
    @test isempty(minandmax2est(f))

    # CHEBFUN2V (1 component):
    f = chebfun2v((x, y) -> x, [-2, -1, 3, 6])
    box = minandmax2est(f)
    @test length(box) == 2
    @test norm(box - [-2, -1]) < tol

    # CHEBFUN2V (2 components):
    F = chebfun2v((x, y) -> x, (x, y) -> y, [-2, -1, 3, 6])
    box = minandmax2est(F)
    @test length(box) == 4
    @test norm(box - [-2, -1, 3, 6]) < tol

    # CHEBFUN2V (3 components):
    F = chebfun2v((x, y) -> x, (x, y) -> y, (x, y) -> x + y, [-2, -1, 3, 6])
    box = minandmax2est(F)
    @test length(box) == 6
end

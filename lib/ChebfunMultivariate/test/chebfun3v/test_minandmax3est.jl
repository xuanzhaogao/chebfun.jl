# Port of tests/chebfun3v/test_minandmax3est.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/minandmax3est" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3v()
    @test isempty(minandmax3est(f))

    # CHEBFUN3V (1 component)
    f = chebfun3v((x, y, z) -> x, [-2, 4, -1, 1, -1, 1])
    mM = minandmax3est(f)
    @test length(mM) == 2
    @test norm(mM - [-2, 4]) < tol

    # CHEBFUN3V (3 components)
    f = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z, [-2, 4, 3, 17, -1, 42])
    mM = minandmax3est(f)
    @test length(mM) == 6
    @test norm(mM - [-2, 4, 3, 17, -1, 42]) < tol
end

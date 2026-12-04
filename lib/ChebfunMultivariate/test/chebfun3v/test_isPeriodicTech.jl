# Port of tests/chebfun3v/test_isPeriodicTech.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/isPeriodicTech" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3v((x, y, z) -> x, (x, y, z) -> y)
    @test !isPeriodicTech(f)

    f1 = chebfun3((x, y, z) -> cos(pi * x), "trig")
    f2 = chebfun3((x, y, z) -> sin(pi * y), "trig")
    @test isPeriodicTech([f1; f2])
    @test isPeriodicTech([f1; f2; f2])
    F = [f1; f2]
    @test isPeriodicTech([F; f2])
end

# Port of tests/chebfun2v/test_isPeriodicTech.m
# Test isPeriodicTech().
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/isPeriodicTech" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps

    f = chebfun2v((x, y) -> x, (x, y) -> y)
    @test !isPeriodicTech(f)

    f1 = chebfun2((x, y) -> cos(pi * x), [-1, 1, -pi, pi], "trig")
    f2 = chebfun2((x, y) -> sin(y), [-1, 1, -pi, pi], "trig")
    f = [f1; f2]
    @test isPeriodicTech(f)
    f = [f1; f1; f2]
    @test isPeriodicTech(f)
end

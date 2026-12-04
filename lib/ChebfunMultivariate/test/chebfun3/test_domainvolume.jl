# Port of tests/chebfun3/test_domainvolume.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/domainvolume" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps
    ff = (x, y, z) -> cos(x + y + z)
    f = chebfun3(ff)
    @test domainvolume(f) == 8

    dom = [-1, 2, -2, 1, -3, 0]
    f = chebfun3(ff, dom)
    @test domainvolume(f) == 27

    dom = [-pi, pi, -pi, pi, -pi, pi]
    f = chebfun3(ff, "trig", dom)
    @test abs(domainvolume(f) - (2pi)^3) < tol
end

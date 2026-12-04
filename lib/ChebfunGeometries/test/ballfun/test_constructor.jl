# Port of tests/ballfun/test_constructor.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/constructor" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Can we make a ballfun object:
    f = ballfun(ones(11, 10, 10))
    @test f isa BallFun
end

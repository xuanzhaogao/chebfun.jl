# Port of tests/ballfun/test_constructor.m
using Chebfun, Test, LinearAlgebra
@testset "ballfun/constructor" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Can we make a ballfun object:
    f = ballfun(ones(11, 10, 10))
    @test f isa BallFun
end

# Port of tests/chebfun3/test_std3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/std3" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3(10) # (x,y,z)-std of any fixed value is zero.
    exact = 0
    h = std3(f)
    @test norm(h - exact) < tol
end

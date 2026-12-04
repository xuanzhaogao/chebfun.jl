# Port of tests/chebfun3/test_mean2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/mean2" begin
    pref = chebfunpref()
    tol = pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> x^2 * y^4 * exp(z))
    g = chebfun(z -> exp(z) / 15)
    @test norm(mean2(f) - g) < tol
end

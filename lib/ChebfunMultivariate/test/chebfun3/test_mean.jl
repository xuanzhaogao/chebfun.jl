# Port of tests/chebfun3/test_mean.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/mean" begin
    pref = chebfunpref()
    tol = pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> x^2 * y^4 * exp(z))
    @test begin
        g = chebfun2((y, z) -> y^4 * exp(z) / 3)
        norm(mean(f) - g) < tol
    end
end

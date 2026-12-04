# Port of tests/chebfun3/test_mean3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/mean3" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> x^2 * y^4 * exp(z))
    exact = (exp(1) - exp(-1)) / 30
    @test abs(mean3(f) - exact) < tol
    ff = (x, y, z) -> sin(pi * x)^2 + sin(pi * (y + z))^2
    f = chebfun3(ff)
    exact = 1
    @test abs(mean3(f) - exact) < tol
end

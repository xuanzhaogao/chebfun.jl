# Port of tests/chebfun3/test_mean.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun3/mean" begin
    pref = chebfunpref()
    tol = pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> x^2 * y^4 * exp(z))
    # needs chebfun2: chebfun2 constructor (sum(f) of a chebfun3 is a chebfun2)
    @test_broken begin
        g = chebfun2((y, z) -> y^4 * exp(z) / 3)
        norm(mean(f) - g) < tol
    end
end

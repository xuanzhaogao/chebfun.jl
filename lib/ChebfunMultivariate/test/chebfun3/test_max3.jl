# Port of tests/chebfun3/test_max3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/max3" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> cos(x * y * z))
    g = chebfun(x -> 1 + 0 * x)
    h1 = max3(f)
    @test norm(h1 - g) < tol
    f = chebfun3((x, y, z) -> sin(x + y + z))
    h2 = max3(f)
    @test norm(h2 - g) < tol
end

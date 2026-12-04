# Port of tests/chebfun3/test_complex.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/complex" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> sin(x * y * z))
    g = chebfun3((x, y, z) -> cos(x * y * z))
    h = chebfun3((x, y, z) -> sin(x * y * z) + 1im * cos(x * y * z))
    @test norm(h - complex(f, g)) < tol
end

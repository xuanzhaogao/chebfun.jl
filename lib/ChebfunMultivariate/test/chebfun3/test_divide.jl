# Port of tests/chebfun3/test_divide.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/divide" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> cos(x * y * z))
    g = chebfun3((x, y, z) -> cos(x * y * z) / 2)
    @test norm(f ./ 2 - g) < tol
    @test norm(f / 2 - g) < tol
    @test norm(2 .\ f - g) < tol
    @test norm(2 \ f - g) < tol
end

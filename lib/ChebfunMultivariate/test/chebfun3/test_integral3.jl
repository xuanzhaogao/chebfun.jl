# Port of tests/chebfun3/test_integral3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/integral3" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb3Prefs.chebfun3eps
    @test isempty(integral3(chebfun3()))
    f = chebfun3((x, y, z) -> x, [0, 2, 0, 3, -1, 4])
    I = integral3(f, [0, 1, 0, 2, 0, 3])
    exact = 3
    @test abs(I - exact) < tol
end

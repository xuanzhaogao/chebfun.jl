# Port of tests/chebfun3/test_abs.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/abs" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3((x, y, z) -> cos(x * y * z) + 2)
    @test norm(f - abs(f)) < tol
    @test norm(f - abs(-f)) < tol

    f = chebfun3((x, y, z) -> cos(x * y * z) + 2, [-3, 4, -1, 1, -2, 0])
    @test norm(f - abs(f)) < tol
    @test norm(f - abs(-f)) < tol

    f = chebfun3((x, y, z) -> 0.9x + y^2)
    @test_throws ChebfunError abs(f)
end

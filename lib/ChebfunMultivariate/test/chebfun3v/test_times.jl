# Port of tests/chebfun3v/test_times.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/times" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3((x, y, z) -> cos(x * y * z))
    F = [f; f]
    G = [2 * f; 2 * f]
    H = [f / 2; f / 2]
    K = [f .^ 2; f .^ 2]

    @test norm(2 * F - G) < tol

    @test norm(2 .* F - G) < tol

    @test norm(F * 2 - G) < tol

    @test norm(F .* 2 - G) < tol

    @test norm(F / 2 - H) < tol

    @test norm(F ./ 2 - H) < tol

    @test norm(2 .\ F - H) < tol

    @test norm(2 \ F - H) < tol

    @test norm(F .^ 2 - K) < tol

    @test norm(F .* F - K) < tol
end

# Port of tests/chebfun2v/test_times.m
# Check the Chebfun2v constructor for simple arithmetic operations.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/times" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    f = chebfun2((x, y) -> cos(x * y))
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

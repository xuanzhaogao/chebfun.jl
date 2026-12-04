# Port of tests/spherefunv/test_times_divide.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/times_divide" begin
    # Check the times and divide operations.
    pref = chebfunpref()
    tol = 1e3 * pref.cheb2Prefs.chebfun2eps

    f = spherefun((x, y, z) -> sin(y * z) + cos(2 * x * y))
    F = [f; f; f]
    G = [2 * f; 2 * f; 2 * f]
    H = [f / 2; f / 2; f / 2]
    K = [f .^ 2; f .^ 2; f .^ 2]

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

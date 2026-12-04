# Port of tests/diskfun/test_harmonic.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, SpecialFunctions
@testset "diskfun/harmonic" begin
    tol = 3e2 * chebfunpref().cheb2Prefs.chebfun2eps
    # example: build via jbessel w/known bessel root
    # L = 5, m = 3;
    F = diskfun((t, r) -> sqrt(2) / (sqrt(pi) * abs(besselj(5 + 1, 15.7001740797116))) *
                          besselj(5, 15.7001740797116 * r) * cos(5 * t), "polar")
    G = diskfun_harmonic(5, 3)
    @test norm(F - G) < tol
    F = diskfun((t, r) -> sqrt(2) / (sqrt(pi) * abs(besselj(5 + 1, 15.7001740797116))) *
                          besselj(5, 15.7001740797116 * r) * sin(5 * t), "polar")
    G = diskfun_harmonic(-5, 3)
    @test norm(F - G) < tol
    # L = 0, m = 5;
    F = diskfun((t, r) -> sqrt(2) / (sqrt(2 * pi) * abs(besselj(0 + 1, 14.9309177084877))) *
                          besselj(0, 14.9309177084877 * r), "polar")
    G = diskfun_harmonic(0, 5)
    @test norm(F - G) < tol
    # test orthonormality
    A = diskfun_harmonic(29, 10)
    B = diskfun_harmonic(6, 23)
    C = diskfun_harmonic(-4, 3)
    @test abs(sum2(A .* A) - 1) < tol
    @test abs(sum2(B .* B) - 1) < tol
    @test abs(sum2(A .* B)) < tol
    @test abs(sum2(A .* C)) < tol
    @test abs(sum2(C .* C) - 1) < tol
    # neumann conditions, test orthonormal
    A = diskfun_harmonic(10, 8, "neumann")
    B = diskfun_harmonic(-4, 3, "neumann")
    @test abs(sum2(A .* A) - 1) < tol
    @test abs(sum2(B .* B) - 1) < tol
    @test abs(sum2(A .* B)) < tol
end

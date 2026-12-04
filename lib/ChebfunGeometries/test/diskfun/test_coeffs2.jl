# Port of tests/diskfun/test_coeffs2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
using ChebfunCore: mpower
@testset "diskfun/coeffs2" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = diskfun((t, r) -> r^2, "polar")
    c = [0.5, 0, 0.5]
    @test norm(coeffs2(f) - c) < tol
    f = diskfun((t, r) -> r * sin(t), "polar")
    c = 1im / 2 .* [0 0 0; 1 0 -1]
    @test opnorm(coeffs2(f) - c) < tol
    f = diskfun((t, r) -> r^2 + r * (4 * cos(t) + 2 * sin(t)), "polar")
    c = 1 / 2 .* [0 1 0; 4+2im 0 4-2im; 0 1 0]
    @test opnorm(coeffs2(f) - c) < tol
    f = diskfun((t, r) -> mpower(r, 3) * cos(3 * t) + r^2 * (sin(t))^2, "polar")
    c = (1 / 8) .* [0 -1 0 2 0 -1 0; 3 0 0 0 0 0 3; 0 -1 0 2 0 -1 0; 1 0 0 0 0 0 1]
    @test opnorm(coeffs2(f) - c) < tol
    # Construction from zeros matrix should maintain a zeros coefficient
    # matrix of the same size.
    f = diskfun(zeros(5, 4))
    @test opnorm(coeffs2(f) - zeros(5, 4)) == 0
end

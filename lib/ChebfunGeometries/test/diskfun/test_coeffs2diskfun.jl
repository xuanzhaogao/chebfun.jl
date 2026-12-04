# Port of tests/diskfun/test_coeffs2diskfun.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
using ChebfunCore: mpower
@testset "diskfun/coeffs2diskfun" begin
    tol = 10 * chebfunpref().cheb2Prefs.chebfun2eps
    f = diskfun_coeffs2diskfun(0)
    @test iszero(f)
    f = diskfun((t, r) -> r^2, "polar")
    g = diskfun_coeffs2diskfun(coeffs2(f))
    @test norm(f - g) < tol
    f = diskfun((t, r) -> r * sin(t), "polar")
    g = diskfun_coeffs2diskfun(coeffs2(f))
    @test norm(f - g) < tol
    f = diskfun((x, y) -> exp(-10 * ((x - 0.5 / sqrt(2))^2 + (y - 0.5 / sqrt(2))^2)))
    g = diskfun_coeffs2diskfun(coeffs2(f))
    # (The MATLAB test stores norm(f-g) in pass(4), which passes for any
    # nonzero value; the intent is checked.)
    @test norm(f - g) < tol
    f = diskfun((t, r) -> r * sin(t), "polar")
    c = 1im / 2 .* [0 0 0; 1 0 -1]
    @test norm(f - diskfun_coeffs2diskfun(c)) < tol
    f = diskfun((t, r) -> mpower(r, 3) * cos(3 * t) + r^2 * (sin(t))^2, "polar")
    c = (1 / 8) .* [0 -1 0 2 0 -1 0; 3 0 0 0 0 0 3; 0 -1 0 2 0 -1 0; 1 0 0 0 0 0 1]
    @test norm(f - diskfun_coeffs2diskfun(c)) < tol
end

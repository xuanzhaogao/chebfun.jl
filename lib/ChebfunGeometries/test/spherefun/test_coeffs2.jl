# Port of tests/spherefun/test_coeffs2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: mnorm
@testset "spherefun/coeffs2" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps

    # Test a function with a single nonzero coefficient
    f = spherefun((lambda, theta) -> cos(theta))
    c = [0.5, 0, 0.5]
    @test mnorm(coeffs2(f) - reshape(c, :, 1)) < tol

    f = spherefun((lambda, theta) -> sin(theta) * sin(lambda))
    c = 1 / 4 * [-1 0 1; 0 0 0; 1 0 -1]
    @test mnorm(coeffs2(f) - c) < tol

    f = spherefun((lambda, theta) -> sin(theta) * sin(lambda) + cos(theta))
    c = 1 / 4 * [-1 2 1; 0 0 0; 1 2 -1]
    @test mnorm(coeffs2(f) - c) < tol

    f = spherefun((lambda, theta) -> sin(theta)^2 * sin(lambda) * cos(lambda) + cos(theta)^2)
    c = 1 / 16 * [-1im 0 4 0 1im; 0 0 0 0 0; 2im 0 8 0 -2im; 0 0 0 0 0; -1im 0 4 0 1im]
    @test mnorm(coeffs2(f) - c) < tol

    f = spherefun(zeros(5, 4))
    @test mnorm(coeffs2(f) - zeros(5, 4)) == 0
end

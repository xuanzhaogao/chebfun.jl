# Port of tests/ballfun/test_coeffs3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/coeffs3" begin
    # Example 1
    f = ballfun((r, lam, th) -> 1)
    F = coeffs3(f, 3, 4, 5)
    exact = zeros(3, 4, 5)
    exact[1, 3, 3] = 1
    @test isequal(F, exact)

    # Example 2
    exact = ballfun((r, lam, th) -> -2 * (2 * r^2 * cos(lam)^2 * cos(r^2 * cos(lam)^2 * sin(th)^2) * sin(th)^2 +
                                          sin(r^2 * cos(lam)^2 * sin(th)^2)) +
                                    4 * cos(r^2 * sin(th)^2 * cos(lam)^2), "spherical")
    F = coeffs3(exact, 50, 51, 52)
    f = ballfun(F, "coeffs")
    @test isequal(f, exact) && size(F) == (50, 51, 52)

    # Example 3
    F = coeffs3(exact)
    f = ballfun(F, "coeffs")
    @test isequal(f, exact)

    # Example 4
    F = coeffs3(exact, 50)
    f = ballfun(F, "coeffs")
    @test isequal(f, exact) && size(F) == (50, 50, 50)

    # Example 5
    F = coeffs3(exact, 50, 51)
    f = ballfun(F, "coeffs")
    @test isequal(f, exact) && size(F) == (50, 51, 51)
end

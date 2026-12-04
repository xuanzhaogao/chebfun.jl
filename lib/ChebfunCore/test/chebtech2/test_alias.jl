# Port of tests/chebtech2/test_alias.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: alias, vals2coeffs, coeffs2vals, clenshaw, chebpts, bary, mnorm

@testset "chebtech2/alias" begin
    T = ChebTech2
    # Set a tolerance (pref.chebfuneps doesn't matter)
    tol = 100 * eps()

    # Testing a vector of coefficients.
    c0 = collect(10.0:-1:1)

    # Padding:
    c1 = alias(T, c0, 11)
    @test mnorm([c0; 0] - c1, Inf) == 0

    # Aliasing:
    c2 = alias(T, c0, 9)
    @test mnorm([collect(10.0:-1:4); 4; 2] - c2, Inf) == 0
    c3 = alias(T, c0, 3)
    @test mnorm([18.0, 25, 12] - c3, Inf) == 0

    # Compare against result of evaluating on a smaller grid:
    @test mnorm(vals2coeffs(T, clenshaw(chebpts(T, 9), c0)) - c2, Inf) < tol
    @test mnorm(vals2coeffs(T, clenshaw(chebpts(T, 3), c0)) - c3, Inf) < tol

    # Testing a matrix of coefficients.
    cc = [c0 c0[end:-1:1]]

    # Padding:
    c1 = alias(T, cc, 11)
    @test mnorm([cc; 0 0] - c1, Inf) == 0

    # Aliasing:
    c2 = alias(T, cc, 9)
    @test mnorm(permutedims([10 9 8 7 6 5 4 4 2; 1 2 3 4 5 6 7 18 9]) - c2, Inf) == 0
    c3 = alias(T, cc, 3)
    @test mnorm(permutedims([18 25 12; 15 30 10]) - c3, Inf) == 0

    # Compare against result of evaluating on a smaller grid:
    @test mnorm(vals2coeffs(T, clenshaw(chebpts(T, 9), cc)) - c2, Inf) < tol
    @test mnorm(vals2coeffs(T, clenshaw(chebpts(T, 3), cc)) - c3, Inf) < tol

    # Test aliasing a large tail.
    c0 = 1 ./ collect(1.0:1000) .^ 5
    n = 17
    c1 = alias(T, c0, n)
    # This should give the same result as evaluating via bary.
    v0 = coeffs2vals(T, c0)
    v2 = bary(T, chebpts(T, n), v0)
    c2 = vals2coeffs(T, v2)
    # Check in the infinity norm:
    @test mnorm(c1 - c2, Inf) < n * tol
end

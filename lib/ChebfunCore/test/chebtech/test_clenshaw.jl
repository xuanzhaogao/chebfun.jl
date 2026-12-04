# Port of tests/chebtech/test_clenshaw.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: clenshaw, mnorm

@testset "chebtech/clenshaw" begin
    # Set a tolerance (pref.chebfuneps doesn't matter)
    tol = 10 * eps()

    # Test that a single coefficient is evaluated correctly:
    # For a scalar evaluation:
    c = sqrt(2)
    v = clenshaw(0, c)
    @test c == v

    # For a vector evaluation:
    x = [-0.5; 1]
    v = clenshaw(x, c)
    @test size(v) == (2,) && all(c .== v)

    # For a row vector evaluation with column coefficients:
    c = [c c c]
    v = clenshaw(x, c)
    @test size(v) == (2, 3) && mnorm(repeat(c, 2, 1) - v) == 0

    # Test that a vector coefficient is evaluated correctly:
    # Some simple data :
    c = collect(5.0:-1:1)
    x = [-0.5; -0.1; 1]

    # Scalar coefficient
    v = clenshaw(x, c)
    # Exact values:
    vTrue = [3; 3.1728; 15]
    @test mnorm(v - vTrue, Inf) < tol

    # In vectorised form:
    vTrue2 = [0; 3.6480; 15]
    v = clenshaw(x, [c c[end:-1:1]])
    @test mnorm(v - [vTrue vTrue2], Inf) < tol
end

# Port of tests/chebtech1/test_vals2coeffs.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: vals2coeffs, mnorm

@testset "chebtech1/vals2coeffs" begin
    T = ChebTech1
    # Set a tolerance (pref.chebfuneps doesn't matter)
    tol = 100 * eps()

    # Test that a single value is converted correctly
    v = sqrt(2)
    c = vals2coeffs(T, v)
    @test v == c

    # Simple data (even case)
    v = collect(1.0:6)
    # Exact coefficients
    cTrue = [7 / 2; sqrt(6) / 2 + 5 * sqrt(2) / 6; 0; sqrt(2) / 6; 0; sqrt(6) / 2 - 5 * sqrt(2) / 6]

    # Test real branch
    c = vals2coeffs(T, v)
    @test mnorm(c - cTrue, Inf) < tol
    @test !any(!iszero, imag(c))

    # Test imaginary branch
    c = vals2coeffs(T, im * v)
    @test mnorm(c - im * cTrue, Inf) < tol
    @test !any(!iszero, real(c))

    # Test general branch
    c = vals2coeffs(T, (1 + im) * v)
    @test mnorm(c - (1 + im) * cTrue, Inf) < tol

    # Test for array input
    c = vals2coeffs(T, [v v[end:-1:1]])
    tmp = ones(size(cTrue))
    tmp[2:2:end] .= -1
    @test mnorm(c[:, 1] - cTrue, Inf) < tol && mnorm(c[:, 2] - tmp .* cTrue, Inf) < tol

    # Simple data (odd case)
    v = collect(1.0:5)
    # Exact coefficients
    cTrue = [3; (2 / 5) * (sqrt((5 - sqrt(5)) / 2) + 2 * sqrt((5 + sqrt(5)) / 2)); 0;
             (2 / 5) * (2 * sqrt((5 - sqrt(5)) / 2) - sqrt((5 + sqrt(5)) / 2)); 0]

    # Test real branch
    c = vals2coeffs(T, v)
    @test mnorm(c - cTrue, Inf) < tol
    @test !any(!iszero, imag(c))

    # Test imaginary branch
    c = vals2coeffs(T, im * v)
    @test mnorm(c - im * cTrue, Inf) < tol
    @test !any(!iszero, real(c))

    # Test general branch
    c = vals2coeffs(T, (1 + im) * v)
    @test mnorm(c - (1 + im) * cTrue, Inf) < tol

    # Test for array input
    c = vals2coeffs(T, [v v[end:-1:1]])
    tmp = ones(size(cTrue))
    tmp[end-1:-2:1] .= -1
    @test mnorm(c[:, 1] - cTrue, Inf) < tol && mnorm(c[:, 2] - tmp .* cTrue, Inf) < tol

    # Test for symmetry preservation
    v = kron([1 -1; 1 1], ones(10, 1))
    c = vals2coeffs(T, v)
    @test mnorm(c[2:2:end, 1], Inf) == 0 && mnorm(c[1:2:end, 2], Inf) == 0
end

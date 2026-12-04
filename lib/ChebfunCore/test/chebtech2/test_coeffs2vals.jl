# Port of tests/chebtech2/test_coeffs2vals.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: coeffs2vals, mnorm, flipud

@testset "chebtech2/coeffs2vals" begin
    T = ChebTech2
    # Set a tolerance (pref.chebfuneps doesn't matter)
    tol = 100 * eps()

    # Test that a single coefficient is converted correctly
    c = sqrt(2)
    v = coeffs2vals(T, c)
    @test c == v

    # Some simple data
    c = collect(1.0:5)
    # Exact values
    vTrue = [3; -4 + sqrt(2); 3; -4 - sqrt(2); 15]

    # Test real branch
    v = coeffs2vals(T, c)
    @test mnorm(v - vTrue, Inf) < tol
    @test !any(!iszero, imag(v))

    # Test imaginary branch
    v = coeffs2vals(T, im * c)
    @test mnorm(v - im * vTrue, Inf) < tol
    @test !any(!iszero, real(v))

    # Test general branch
    v = coeffs2vals(T, (1 + im) * c)
    @test mnorm(v - (1 + im) * vTrue, Inf) < tol

    # Test for array input
    v = coeffs2vals(T, [c c[end:-1:1]])
    tmp = ones(size(vTrue))
    tmp[end-1:-2:1] .= -1
    @test mnorm(v[:, 1] - vTrue, Inf) < tol && mnorm(v[:, 2] - tmp .* vTrue, Inf) < tol

    # Test for symmetry preservation
    c = kron(ones(10, 1), Matrix(1.0I, 2, 2))
    v = coeffs2vals(T, c)
    @test mnorm(v[:, 1] - flipud(v[:, 1]), Inf) == 0 &&
          mnorm(v[:, 2] + flipud(v[:, 2]), Inf) == 0
end

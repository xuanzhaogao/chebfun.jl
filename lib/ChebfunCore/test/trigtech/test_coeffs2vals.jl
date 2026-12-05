# Port of tests/trigtech/test_coeffs2vals.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: coeffs2vals

@testset "trigtech/coeffs2vals" begin
    # Set a tolerance (pref.chebfuneps doesn't matter)
    tol = 100 * eps()

    # Test that a single coefficient is converted correctly
    c = sqrt(2)
    v = coeffs2vals(TrigTech, c)
    @test c == v

    union_coeffs = reshape(Union{Float64,ComplexF64}[1.0, 2.0, 3.0], 3, 1)
    @test coeffs2vals(TrigTech, union_coeffs) == coeffs2vals(TrigTech, Float64.(union_coeffs))

    # Simple data (even case)
    c = [0, 0.5, 0, 1, 0, 0.5]
    # Exact values
    f_exact = x -> 1 + cos(2 * pi * x)
    x_pts = trigpts(TrigTech, length(c))
    vTrue = f_exact.(x_pts)

    # Test real branch
    v = coeffs2vals(TrigTech, c)
    @test norm(v - vTrue, Inf) < tol
    @test !any(!iszero, imag.(v))

    # Test imaginary branch
    v = coeffs2vals(TrigTech, im * c)
    @test norm(v - im * vTrue, Inf) < tol
    @test !any(!iszero, real.(v))

    # Test general branch
    v = coeffs2vals(TrigTech, (1 + im) * c)
    @test norm(v - (1 + im) * vTrue, Inf) < tol

    # Test for array input
    v = coeffs2vals(TrigTech, [c -c])
    @test norm(v[:, 1] - vTrue, Inf) < tol && norm(v[:, 2] + vTrue, Inf) < tol

    # Simple data (odd case)
    c = [0.5, 0.5im, 0, 1, 0, -0.5im, 0.5]
    # Exact values
    f_exact = x -> 1 + sin(2 * pi * x) + cos(3 * pi * x)
    x_pts = trigpts(TrigTech, length(c))
    vTrue = f_exact.(x_pts)

    # Test real branch
    v = coeffs2vals(TrigTech, c)
    @test norm(v - vTrue, Inf) < tol
    @test !any(!iszero, imag.(v))

    # Test imaginary branch
    v = coeffs2vals(TrigTech, im * c)
    @test norm(v - im * vTrue, Inf) < tol
    @test !any(!iszero, real.(v))

    # Test general branch
    v = coeffs2vals(TrigTech, (1 + im) * c)
    @test norm(v - (1 + im) * vTrue, Inf) < tol

    # Test for array input
    v = coeffs2vals(TrigTech, [c -c])
    @test norm(v[:, 1] - vTrue, Inf) < tol && norm(v[:, 2] + vTrue, Inf) < tol

    # Tougher even/odd case
    c = ones(100)
    v = coeffs2vals(TrigTech, c)
    v = [v; v[1:1, :]]
    @test norm(v - reverse(conj.(v); dims = 1)) == 0
    v = coeffs2vals(TrigTech, im * c)
    v = [v; v[1:1, :]]
    @test norm(v + reverse(conj.(v); dims = 1)) == 0
end

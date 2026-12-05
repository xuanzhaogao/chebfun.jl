# Port of tests/trigtech/test_vals2coeffs.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: vals2coeffs

@testset "trigtech/vals2coeffs" begin
    # Set a tolerance (pref.chebfuneps doesn't matter)
    tol = 100 * eps()

    # Test that a single value is converted correctly
    vals = sqrt(2)
    c = vals2coeffs(TrigTech, vals)
    @test vals == c

    union_values = reshape(Union{Float64,ComplexF64}[1.0, 2.0, 3.0], 3, 1)
    @test vals2coeffs(TrigTech, union_values) == vals2coeffs(TrigTech, Float64.(union_values))

    # Simple data (odd case)
    # Exact values
    f_exact = x -> 1 + cos(2 * pi * x)
    x_pts = trigpts(TrigTech, 5)
    vals = f_exact.(x_pts)
    # Exact coefficients
    cTrue = [0.5, 0, 1, 0, 0.5]

    # Test real branch
    c = vals2coeffs(TrigTech, vals)
    @test norm(c - cTrue, Inf) < tol

    # Test imaginary branch
    c = vals2coeffs(TrigTech, im * vals)
    @test norm(c - im * cTrue, Inf) < tol

    # Test general branch
    c = vals2coeffs(TrigTech, (1 + im) * vals)
    @test norm(c - (1 + im) * cTrue, Inf) < tol

    # Test for array input
    c = vals2coeffs(TrigTech, [vals -vals])
    @test norm(c[:, 1] - cTrue, Inf) < tol && norm(c[:, 2] + cTrue, Inf) < tol

    # Simple data (even case)
    x_pts = trigpts(TrigTech, 6)
    # Exact values
    f_exact = x -> 1 + sin(2 * pi * x) + cos(3 * pi * x)
    vals = f_exact.(x_pts)
    # Exact coefficients
    cTrue = [1, 0.5im, 0, 1, 0, -0.5im]

    # Test real branch
    c = vals2coeffs(TrigTech, vals)
    @test norm(c - cTrue, Inf) < tol

    # Test imaginary branch
    c = vals2coeffs(TrigTech, im * vals)
    @test norm(c - im * cTrue, Inf) < tol

    # Test general branch
    c = vals2coeffs(TrigTech, (1 + im) * vals)
    @test norm(c - (1 + im) * cTrue, Inf) < tol

    # Test for array input
    c = vals2coeffs(TrigTech, [vals -vals])
    @test norm(c[:, 1] - cTrue, Inf) < tol && norm(c[:, 2] + cTrue, Inf) < tol

    # Test for symmetry  (uses the top-level trigpts)
    x = trigpts(123)
    vals = [cos.(pi * x) sin.(pi * x) cos.(pi * x) + sin.(pi * x)]
    vals[1, 2] = 0
    c = vals2coeffs(TrigTech, vals)
    @test norm(c[:, 1] - reverse(c[:, 1]), Inf) == 0 &&
          norm(c[:, 2] + reverse(c[:, 2]), Inf) == 0 &&
          norm(c[:, 3] - reverse(c[:, 3]), Inf) > 0 &&
          norm(c[:, 3] + reverse(c[:, 3]), Inf) > 0
end

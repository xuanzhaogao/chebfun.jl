# Port of tests/chebtech1/test_extrapolate.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: extrapolate, chebpts, techPref

@testset "chebtech1/extrapolate" begin
    pref = techPref(ChebTech1)
    # Set a tolerance:
    tol = 100 * pref.chebfuneps

    n = 17
    x = chebpts(ChebTech1, n)
    f = chebtech1()

    for k in 1:2
        # Test once for a vector of coeffs and against for a matrix.

        # Interior NaN;
        values = sin.(x .- x[4]) ./ (x .- x[4])
        newValues = extrapolate(f, values)[1]
        @test all(abs.(newValues[4, :] .- 1) .< tol)

        # Interior Inf;
        values = sin.(x .- x[4] .- eps()) ./ (x .- x[4])
        newValues = extrapolate(f, values)[1]
        @test all(abs.(newValues[4, :] .- 1) .< tol)

        # Make x a matrix and repeat:
        x = repeat(x, 1, 2)
    end
end

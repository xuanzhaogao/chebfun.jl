# Port of tests/chebtech2/test_extrapolate.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: extrapolate, chebpts, techPref

@testset "chebtech2/extrapolate" begin
    pref = techPref(ChebTech2)
    # Set a tolerance:
    tol = 100 * pref.chebfuneps
    # MATLAB `any` ignores NaN entries:
    manynz(A) = any(v -> v != 0 && !isnan(v), A)

    n = 17
    x = chebpts(ChebTech2, n)
    f = chebtech2()

    for k in 1:2
        # Test once for a vector of coeffs and against for a matrix.

        # Interior NaN;
        values = sin.(x) ./ x
        newValues = extrapolate(f, values)[1]
        @test all(abs.(newValues[div(n + 1, 2), :] .- 1) .< tol)

        # Interior Inf;
        values = sin.(x .- eps()) ./ x
        newValues = extrapolate(f, values)[1]
        @test all(abs.(newValues[div(n + 1, 2), :] .- 1) .< tol)

        # Extrapolate left end:
        values = sign.(x .+ 1)
        values[1, :] .= NaN
        newValues = extrapolate(f, values)[1]
        @test all(abs.(newValues[1, :] .- 1) .< tol)

        # Extrapolate right end:
        values = sign.(x .- 1)
        values[end, :] .= NaN
        newValues = extrapolate(f, values)[1]
        @test all(abs.(newValues[end, :] .+ 1) .< tol)

        # Check reverting of endpoint values:
        values = sin.(x)
        newValues = extrapolate(f, values)[1]
        @test !manynz(vec(values) - vec(newValues))

        values = sin.(x) ./ x
        newValues = extrapolate(f, values)[1]
        @test !manynz(vec(values) - vec(newValues))

        # Make x a matrix and repeat:
        x = repeat(x, 1, 2)
    end
end

# Port of tests/chebtech/test_scaleInvariance.m
# Test vertical scale invariance of chebtech construction.
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref

@testset "chebtech/scaleInvariance" begin
    pref = techPref(ChebTech2)
    # MATLAB `any` ignores NaN entries:
    manynz(A) = any(v -> v != 0 && !isnan(v), A)
    for testclass in (ChebTech1, ChebTech2)
        pref.happinessCheck = "classic"
        # Choose a test function and make a chebtech:
        F = x -> sin(10000 * x)
        f = make(testclass, F, nothing, pref)
        # Require scale*chebtech(f) = chebtech(scale*f)):
        scale = 2.0^300
        f1 = make(testclass, x -> F(x) * scale, nothing, pref)
        @test size(f.coeffs) == size(f1.coeffs) && !manynz(f.coeffs - f1.coeffs / scale)
        # Require chebtech(f)/scale = chebtech(f/scale):
        f2 = make(testclass, x -> F(x) / scale, nothing, pref)
        @test size(f.coeffs) == size(f2.coeffs) && !manynz(f.coeffs - f2.coeffs * scale)

        pref.happinessCheck = "strict"
        # Choose a test function and make a chebtech:
        F = x -> sin(10000 * x)
        f = make(testclass, F, nothing, pref)
        # Require scale*chebtech(f) = chebtech(scale*f)):
        scale = 2.0^300
        f1 = make(testclass, x -> F(x) * scale, nothing, pref)
        @test size(f.coeffs) == size(f1.coeffs) && !manynz(f.coeffs - f1.coeffs / scale)
        # Require chebtech(f)/scale = chebtech(f/scale):
        f2 = make(testclass, x -> F(x) / scale, nothing, pref)
        @test size(f.coeffs) == size(f2.coeffs) && !manynz(f.coeffs - f2.coeffs * scale)
    end
end

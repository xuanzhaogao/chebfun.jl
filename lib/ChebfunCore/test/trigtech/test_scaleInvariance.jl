# Port of tests/trigtech/test_scaleInvariance.m
# Test vertical scale invariance of TRIGTECH construction.
using ChebfunCore, Test
using ChebfunCore: make, techPref

@testset "trigtech/scaleInvariance" begin
    pref = techPref(TrigTech)

    # Test CLASSICCHECK.
    pref.happinessCheck = "classic"

    # Choose a test function and make a TRIGTECH.
    F = x -> sin(10 * pi * x)
    f = make(TrigTech, F, nothing, pref)

    # Require scale*TRIGTECH(f) = TRIGTECH(scale*f)).
    scale = 2.0^300
    f1 = make(TrigTech, x -> F(x) * scale, nothing, pref)
    @test size(f.coeffs) == size(f1.coeffs) && !any(!iszero, f.coeffs - f1.coeffs / scale)

    # Require TRIGTECH(f)/scale = TRIGTECH(f/scale).
    f2 = make(TrigTech, x -> F(x) / scale, nothing, pref)
    @test size(f.coeffs) == size(f2.coeffs) && !any(!iszero, f.coeffs - f2.coeffs * scale)

    # Test STRICTCHECK. (No STRICTCHECK for the moment for TRIGTECH objects.)
end

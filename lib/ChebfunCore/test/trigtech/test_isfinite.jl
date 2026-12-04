# Port of tests/trigtech/test_isfinite.m
using ChebfunCore, Test
using ChebfunCore: make, techPref

@testset "trigtech/isfinite" begin
    pref = techPref(TrigTech)

    # Test a scalar-valued function.
    y = ones(11)
    y[4] = Inf
    f = make(TrigTech, ValsCoeffs(nothing, y), nothing, nothing)
    @test !isfinite(f)

    # Test an array-valued function.
    y = ones(11)
    y[4] = Inf
    f = make(TrigTech, ValsCoeffs(nothing, y), nothing, pref)
    @test !isfinite(f)

    # Test a finite scalar-valued function.
    p = pref
    f = make(TrigTech, x -> x, nothing, pref)
    @test isfinite(f)

    # Test a finite array-valued function.
    f = make(TrigTech, x -> [x, x], nothing, pref)
    @test isfinite(f)
end

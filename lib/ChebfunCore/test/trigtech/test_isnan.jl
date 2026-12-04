# Port of tests/trigtech/test_isnan.m
using ChebfunCore, Test
using ChebfunCore: make, techPref

@testset "trigtech/isnan" begin
    pref = techPref(TrigTech)

    # Test a scalar-valued function.
    f = make(TrigTech, x -> cos(pi * x), nothing, pref)
    @test !isnan(f)

    # Test an array-valued function.
    f = make(TrigTech, x -> [cos(pi * x), cos(pi * x)^2], nothing, pref)
    @test !isnan(f)

    # Artificially construct and test a NaN-valued function.
    f = make(TrigTech, NaN)
    @test isnan(f)

    # Test a NaN scalar-valued function.
    pass4 = try
        f = make(TrigTech, x -> cos(pi * x) + NaN)
        isnan(f)
    catch ME
        lowercase(ME.message) == lowercase("Cannot handle functions that evaluate to Inf or NaN.")
    end
    @test pass4

    # Test a NaN array-valued function.
    pass5 = try
        f = make(TrigTech, x -> [cos(pi * x) + NaN, cos(pi * x)])
        isnan(f)
    catch ME
        lowercase(ME.message) == lowercase("Cannot handle functions that evaluate to Inf or NaN.")
    end
    @test pass5
end

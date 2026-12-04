# Port of tests/trigtech/test_isinf.m
using ChebfunCore, Test
using ChebfunCore: make, techPref

@testset "trigtech/isinf" begin
    pref = techPref(TrigTech)

    # Test a scalar-valued function.
    y = ones(11)
    y[4] = Inf
    f = make(TrigTech, ValsCoeffs(nothing, y), nothing, nothing)
    @test isinf(f)

    # Test an array-valued function.
    y = ones(11)
    y[4] = Inf
    f = make(TrigTech, ValsCoeffs(nothing, y), nothing, nothing)
    @test isinf(f)

    # Test a finite scalar-valued function.
    f = make(TrigTech, x -> cos(pi * x), nothing, pref)
    @test !isinf(f)

    # Test a finite array-valued function.
    f = make(TrigTech, x -> [cos(pi * x), cos(pi * x)], nothing, pref)
    @test !isinf(f)
end

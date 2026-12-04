# Port of tests/trigtech/test_isreal.m
using ChebfunCore, Test
using ChebfunCore: make, techPref

@testset "trigtech/isreal" begin
    pref = techPref(TrigTech)

    # Test a scalar-valued function.
    f = make(TrigTech, x -> sin(100 * pi * x) + im * sin(cos(10 * pi * x)), nothing, pref)
    @test !isreal(f)

    f = make(TrigTech, x -> im * cos(pi * x), nothing, pref)
    @test !isreal(f)

    f = make(TrigTech, x -> sin(pi * x), nothing, pref)
    @test isreal(f)

    # Test an array-valued function.
    f = make(TrigTech, x -> [sin(100 * pi * x) + im * sin(cos(10 * pi * x)), cos(10 * pi * x)], nothing, pref)
    @test !isreal(f)

    f = make(TrigTech, x -> [im * cos(pi * x), cos(sin(pi * x))], nothing, pref)
    @test !isreal(f)

    f = make(TrigTech, x -> [sin(20 * pi * x), cos(sin(pi * x))], nothing, pref)
    @test isreal(f)
end

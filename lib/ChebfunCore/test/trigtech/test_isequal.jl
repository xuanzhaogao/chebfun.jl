# Port of tests/trigtech/test_isequal.m
using ChebfunCore, Test
using ChebfunCore: make, techPref

@testset "trigtech/isequal" begin
    pref = techPref(TrigTech)

    f = make(TrigTech, x -> sin(200 * pi * x), nothing, pref)
    g = f
    @test isequal(f, g) && isequal(g, f)

    g = make(TrigTech, x -> cos(200 * pi * x), nothing, pref)
    @test !isequal(f, g)

    g = make(TrigTech, x -> [sin(200 * pi * x), cos(200 * pi * x)], nothing, pref)
    @test !isequal(f, g)

    f = g
    @test isequal(f, g)

    g = make(TrigTech, x -> [sin(200 * pi * x), exp(im * 200 * pi * x)], nothing, pref)
    @test !isequal(f, g)
end

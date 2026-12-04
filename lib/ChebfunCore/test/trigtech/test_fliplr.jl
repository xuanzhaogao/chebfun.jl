# Port of tests/trigtech/test_fliplr.m
using ChebfunCore, Test
using ChebfunCore: make, techPref, fliplr

@testset "trigtech/fliplr" begin
    pref = techPref(TrigTech)

    # Conduct a few very straightforward tests.
    f = make(TrigTech, x -> cos(pi * x), nothing, pref)
    @test isequal(f, fliplr(f))

    f = make(TrigTech, x -> [sin(pi * x), cos(pi * x)], nothing, pref)
    g = make(TrigTech, x -> [cos(pi * x), sin(pi * x)], nothing, pref)
    @test isequal(fliplr(f), g)
end

# Port of tests/trigtech/test_length.m
using ChebfunCore, Test
using ChebfunCore: make, techPref

@testset "trigtech/length" begin
    pref = techPref(TrigTech)

    f = make(TrigTech, x -> tanh(sin(pi * x)), nothing, pref)
    @test length(f) == size(f.coeffs, 1)

    f = make(TrigTech, x -> tanh.([sin(pi * x), cos(pi * x), im * exp(x)]), nothing, pref)
    @test length(f) == size(f.coeffs, 1)

    p = copy(pref)
    p.fixedLength = 101
    f = make(TrigTech, x -> [sin(pi * x), cos(pi * x), exp(im * pi * x)], nothing, p)
    @test length(f) == 101
end

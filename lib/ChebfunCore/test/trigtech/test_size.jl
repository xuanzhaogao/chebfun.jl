# Port of tests/trigtech/test_size.m
using ChebfunCore, Test
using ChebfunCore: make, techPref

@testset "trigtech/size" begin
    pref = techPref(TrigTech)

    f = make(TrigTech, x -> sin(10 * pi * x), nothing, pref)
    @test size(f) == size(f.coeffs)

    f = make(TrigTech, x -> [sin(19 * pi * x), cos(22 * pi * x), exp(10im * pi * x)], nothing, pref)
    @test size(f) == size(f.coeffs)

    p = copy(pref)
    p.fixedLength = 101
    f = make(TrigTech, x -> [sin(19 * pi * x), cos(22 * pi * x), exp(10im * pi * x)], nothing, p)
    @test size(f) == (101, 3)
end

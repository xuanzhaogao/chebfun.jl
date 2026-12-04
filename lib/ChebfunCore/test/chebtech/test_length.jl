# Port of tests/chebtech/test_length.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref

@testset "chebtech/length" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        f = make(testclass, x -> sin(x), nothing, pref)
        @test length(f) == size(f.coeffs, 1)

        f = make(testclass, x -> [sin(x), cos(x), im * exp(x)], nothing, pref)
        @test length(f) == size(f.coeffs, 1)

        p = copy(pref)
        p.fixedLength = 101
        f = make(testclass, x -> [sin(x), cos(x), im * exp(x)], nothing, p)
        @test length(f) == 101
    end
end

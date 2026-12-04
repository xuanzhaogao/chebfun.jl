# Port of tests/chebtech/test_size.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref

@testset "chebtech/size" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        f = make(testclass, x -> sin(x), nothing, pref)
        @test size(f) == size(f.coeffs)

        f = make(testclass, x -> [sin(x), cos(x), im * exp(x)], nothing, pref)
        @test size(f) == size(f.coeffs)

        p = copy(pref)
        p.fixedLength = 101
        f = make(testclass, x -> [sin(x), cos(x), im * exp(x)], nothing, p)
        @test size(f) == (101, 3)
    end
end

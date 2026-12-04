# Port of tests/chebtech/test_iszero.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref

@testset "chebtech/iszero" begin
    pref = techPref(ChebTech2)
    for testclass in (ChebTech1, ChebTech2)
        f = make(testclass, 0, nothing, pref)
        f.coeffs = [0 1 0; 0 0 NaN]
        # iszero([0;0]) = 1, iszero([1;0]) = 0, iszero([0;NaN]) = 0.
        @test all(iszero(f) .== [1 0 0])

        # iszero(0) = 1, iszero(NaN) = 0, iszero(1) = 0.
        f.coeffs = [0 NaN 1]
        @test all(iszero(f) .== [1 0 0])

        f.coeffs = [0, NaN, 1]
        @test all(iszero(f) .== 0)

        # iszero(0) = 1.
        f.coeffs = zeros(3, 1)
        @test all(iszero(f) .== 1)

        # iszero(NaN) = 0.
        f.coeffs = NaN
        @test all(iszero(f) .== 0)
    end
end

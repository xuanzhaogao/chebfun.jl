# Port of tests/trigtech/test_iszero.m
using ChebfunCore, Test
using ChebfunCore: make, techPref

@testset "trigtech/iszero" begin
    pref = techPref(TrigTech)

    f = make(TrigTech, 0, pref)
    f.values = [0 1 0; 0 0 NaN]

    # iszero([0;0]) = 1, iszero([1;0]) = 0, iszero([0;NaN]) = 0.
    @test all(iszero(f) .== [1 0 0])

    # iszero(0) = 1, iszero(NaN) = 0, iszero(1) = 0.
    f.values = [0 NaN 1]
    @test all(iszero(f) .== [1 0 0])
    f.values = permutedims([0 NaN 1])
    @test all(iszero(f) .== 0)

    # iszero(0) = 1.
    f.values = zeros(3, 1)
    @test all(iszero(f) .== 1)

    # iszero(NaN) = 0.
    f.values = NaN
    @test all(iszero(f) .== 0)
end

# Port of tests/misc/test_smoothie.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using Statistics: std

@testset "misc/smoothie" begin
    Random.seed!(0)
    pref = chebfunpref()

    f = smoothie()
    s = std(f)
    @test (s > 0.2) & (s < 5)

    f = smoothie("trig")
    s = std(f)
    @test (s > 0.2) & (s < 5)

    f = smoothie([-0.1, 0.1])
    s = std(f)
    @test (s > 0.1) & (s < 5)

    f = smoothie([-3, 3])
    s = std(f)
    @test (s > 0.2) & (s < 5)

    f = smoothie("complex")
    s = std(f)
    @test (s > 0.2) & (s < 5)

    f = smoothie("trig", "complex", [-7, -6])
    s = std(f)
    @test (s > 0.2) & (s < 5)

    f = smoothie(3)
    @test size(f, 2) == 3
end

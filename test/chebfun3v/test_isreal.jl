# Port of tests/chebfun3v/test_isreal.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun3v/isreal" begin
    f = chebfun3v((x, y, z) -> x, (x, y, z) -> y - z)
    @test isreal(f)

    f = chebfun3v((x, y, z) -> 1im * x, (x, y, z) -> y - z)
    @test !isreal(f)

    f = real(chebfun3v((x, y, z) -> 1im * x, (x, y, z) -> y - z))
    @test isreal(f)
end

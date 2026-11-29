# Port of tests/chebfun3v/test_size.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun3v/size" begin
    # Check two components:
    F = chebfun3v((x, y, z) -> cos(x), (x, y, z) -> sin(x + y + z))
    @test all(collect(size(F)) .== [2, Inf, Inf, Inf])

    # Check three components:
    F = chebfun3v((x, y, z) -> cos(x), (x, y, z) -> sin(y), (x, y, z) -> cos(z))
    @test all(collect(size(F)) .== [3, Inf, Inf, Inf])
end

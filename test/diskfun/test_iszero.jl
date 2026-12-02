# Port of tests/diskfun/test_iszero.m
using Chebfun, Test
@testset "diskfun/iszero" begin
    f = diskfun((x, y) -> 0 + 0 * x)
    @test iszero(f)
    f = diskfun((x, y) -> cos(x))
    @test !iszero(f)
end

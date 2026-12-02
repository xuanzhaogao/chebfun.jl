# Port of tests/diskfunv/test_plotting.m
using Chebfun, Test
using Chebfun: quiver
@testset "diskfunv/plotting" begin
    F = grad(diskfun((x, y) -> x * cos(y)))
    @test !ishold(quiver(F))
end

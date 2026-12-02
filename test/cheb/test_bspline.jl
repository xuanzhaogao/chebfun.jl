# Port of tests/cheb/test_bspline.m.
using Chebfun, Test

@testset "bspline" begin
    @test cheb.bspline(4) isa ChebMatrix
end

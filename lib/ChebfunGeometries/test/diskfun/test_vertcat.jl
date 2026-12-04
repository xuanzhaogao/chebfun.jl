# Port of tests/diskfun/test_vertcat.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test
@testset "diskfun/vertcat" begin
    f = diskfun((x, y) -> cos(x))
    F = [f; f]   # check that this works
    @test iszero(F(1) - f)
    # Note that this does not work:
    f = diskfun((x, y) -> cos(x))
    @test_throws Exception [f; f; f]
end

# Port of tests/diskfun/test_isempty.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test
@testset "diskfun/isempty" begin
    f = diskfun()
    @test isempty(f)
    f = diskfun((x, y) -> cos(x))
    @test !isempty(f)
end

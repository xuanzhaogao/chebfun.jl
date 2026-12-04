# Port of tests/diskfunv/test_size.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test
@testset "diskfunv/size" begin
    # Check three components, which is all that is allowed right now
    F = diskfunv((x, y) -> cos(x), (x, y) -> sin(y))
    @test all(collect(size(F)) .== [2, Inf, Inf])
    @test size(F, 1) == 2
    @test size(F, 2) == Inf
    @test size(F, 3) == Inf
    # check transpose
    F = F'
    @test all(collect(size(F)) .== [Inf, Inf, 2])
    @test size(F, 1) == Inf
    @test size(F, 2) == Inf
    @test size(F, 3) == 2
end

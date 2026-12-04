# Port of tests/chebfun3/test_ndf.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/ndf" begin
    f = chebfun3()
    @test ndf(f) == 0

    ff = (x, y, z) -> 10
    f = chebfun3(ff)
    @test ndf(f) == 4

    f = chebfun3((x, y, z) -> x, [-1, 2, -pi / 2, pi, -3, 1])
    @test ndf(f) == 5
    f = chebfun3((x, y, z) -> y)
    @test ndf(f) == 5
    f = chebfun3((x, y, z) -> z, [-1, 2, -pi / 2, pi, -3, 1])
    @test ndf(f) == 5

    ff = (x, y, z) -> sin(pi * (x + y + z))
    f = chebfun3(ff)
    rX, rY, rZ = rank(f; nargout = 3)
    m, n, p = length(f; nargout = 3)
    ndf_f = rX * m + rY * n + rZ * p + rX * rY * rZ
    @test ndf(f) == ndf_f
end

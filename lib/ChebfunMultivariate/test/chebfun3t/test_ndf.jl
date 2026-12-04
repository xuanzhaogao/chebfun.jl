# Port of tests/chebfun3t/test_ndf.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3t/ndf" begin
    # Test CHEBFUN3T/NDF
    f = chebfun3t()
    @test ndf(f) == 0

    ff = (x, y, z) -> 10
    f = chebfun3t(ff)
    @test ndf(f) == 1

    f = chebfun3t((x, y, z) -> x, [-1, 2, -pi / 2, pi, -3, 1])
    @test ndf(f) == 2

    f = chebfun3t((x, y, z) -> y, [-1, 2, -pi / 2, pi, -3, 1])
    @test ndf(f) == 2

    f = chebfun3t((x, y, z) -> z, [-1, 2, -pi / 2, pi, -3, 1])
    @test ndf(f) == 2

    ff = (x, y, z) -> sin(pi * (x + y + z))
    f = chebfun3t(ff)
    ndf_f = prod(size(f.coeffs))
    @test ndf(f) == ndf_f
end

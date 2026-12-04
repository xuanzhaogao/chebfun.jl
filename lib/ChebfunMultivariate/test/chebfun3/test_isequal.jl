# Port of tests/chebfun3/test_isequal.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/isequal" begin
    f = chebfun3((x, y, z) -> cos(x * y * z))
    g = chebfun3((x, y, z) -> sin(x + y^2 - z^3))
    @test isequal(f, f)
    @test !isequal(f, g)
end

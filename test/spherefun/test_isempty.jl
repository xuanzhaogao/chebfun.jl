# Port of tests/spherefun/test_isempty.m
using Chebfun, Test, LinearAlgebra, Random
@testset "spherefun/isempty" begin
    f = spherefun()
    @test isempty(f)
    f = spherefun((x, y, z) -> cos(x))
    @test !isempty(f)
end

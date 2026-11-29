using Chebfun, Test, LinearAlgebra, Random
using Chebfun: linspace, _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_isequal.m
@testset "chebfun2/isequal" begin
    f = chebfun2((x, y) -> cos(x * y))
    g = chebfun2((x, y) -> sin(x + y^2))
    @test isequal(f, f)
    @test !isequal(f, g)
end

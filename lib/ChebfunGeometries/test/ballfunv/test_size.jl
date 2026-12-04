# Port of tests/ballfunv/test_size.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/size" begin
    # Example 1
    Vx = ballfun((x, y, z) -> 1)
    Vy = ballfun((x, y, z) -> 1)
    Vz = ballfun((x, y, z) -> x)
    S = [1 1 1; 1 1 1; 2 3 3]
    V = ballfunv(Vx, Vy, Vz)
    @test isequal(S, size(V))
end

# Port of tests/ballfunv/test_iszero.m
using Chebfun, Test, LinearAlgebra
@testset "ballfunv/iszero" begin
    # Test with vector 1-1
    f = ballfun(ones(19, 20, 22))
    F = ballfunv(f, f, f)
    G = F - F
    @test iszero(G)
end

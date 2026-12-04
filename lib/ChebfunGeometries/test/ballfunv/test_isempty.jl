# Port of tests/ballfunv/test_isempty.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/isempty" begin
    # Example 1:
    v = ballfunv()
    @test isempty(v)

    # Example 2:
    f = ballfun(1)
    g = ballfun()
    v = ballfunv(f, g, f)
    @test !isempty(v)

    # Example 3:
    f = ballfun(1)
    v = ballfunv(f, f, f)
    @test !isempty(v)
end

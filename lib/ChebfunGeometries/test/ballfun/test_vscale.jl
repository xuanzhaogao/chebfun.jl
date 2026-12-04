# Port of tests/ballfun/test_vscale.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/vscale" begin
    tol = 1e-2

    # Example 1 : x
    f = ballfun((x, y, z) -> x)
    v = vscale(f)
    @test norm(v - 1) < tol

    # Example 2 : -x^2
    f = ballfun((x, y, z) -> -x^2)
    v = vscale(f)
    @test norm(v - 1) < tol

    # Example 3 : 5*y
    f = ballfun((x, y, z) -> 5 * y)
    v = vscale(f)
    @test norm(v - 5) < tol
end

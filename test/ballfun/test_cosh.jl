# Port of tests/ballfun/test_cosh.m
using Chebfun, Test, LinearAlgebra
@testset "ballfun/cosh" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Example 1
    f = cosh(ballfun((x, y, z) -> y))
    exact = ballfun((x, y, z) -> cosh(y))
    @test norm(f - exact) < tol
end

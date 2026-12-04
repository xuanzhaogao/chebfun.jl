# Port of tests/ballfun/test_laplacian.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/laplacian" begin
    pref = chebfunpref()
    tol = 1e6 * pref.techPrefs.chebfuneps

    # Test with different parity of m,p
    # Example 1:
    f = ballfun((x, y, z) -> x^2 + y^2 + z^2)
    g = laplacian(f)
    exact = ballfun((x, y, z) -> 6)
    @test norm(g - exact) < tol
end

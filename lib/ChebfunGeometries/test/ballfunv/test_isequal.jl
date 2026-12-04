# Port of tests/ballfunv/test_isequal.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/isequal" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    # Test with function 1
    f = ballfun(ones(21, 18, 22))
    F = ballfunv(f, f, f)
    G = F + F - F
    @test isequal(F, G) && isequal(G, F)
end

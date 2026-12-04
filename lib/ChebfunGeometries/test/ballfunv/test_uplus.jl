# Port of tests/ballfunv/test_uplus.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/uplus" begin
    pref = chebfunpref()
    tol = 1e2 * pref.techPrefs.chebfuneps

    F1 = ballfun((x, y, z) -> sin(x))
    F2 = ballfun((x, y, z) -> cos(y))
    F3 = ballfun((x, y, z) -> z)
    F = ballfunv(F1, F2, F3)
    G = +F
    @test norm(F - G) < tol
end

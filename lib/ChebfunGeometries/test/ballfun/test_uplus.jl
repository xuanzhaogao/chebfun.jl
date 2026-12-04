# Port of tests/ballfun/test_uplus.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfun/uplus" begin
    pref = chebfunpref()
    tol = 1e4 * pref.techPrefs.chebfuneps

    f = ballfun((x, y, z) -> cos(z) * y + sin(x))
    g = +f
    @test norm(f - g) < tol
end

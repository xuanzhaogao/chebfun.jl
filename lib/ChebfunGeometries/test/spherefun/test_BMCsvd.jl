# Port of tests/spherefun/test_BMCsvd.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/BMCsvd" begin
    tol = 1e3 * chebfunpref().cheb2Prefs.chebfun2eps
    f = spherefun((x, y, z) -> sin(pi * x * y) + sin(pi * x * z))
    s = BMCsvd(f)
    @test s[end] < 1e3 * tol
    g = 100 * f
    t = BMCsvd(g)
    @test norm(s - t / 100) < tol
end

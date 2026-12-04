# Port of tests/spherefun/test_power.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: mnorm, mpower
@testset "spherefun/power" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = spherefun((x, y, z) -> z)
    g = spherefun((x, y, z) -> z^2)
    @test mnorm(sample(f, 100, 100) .^ 2 - sample(g, 100, 100), Inf) < tol
    f = spherefun((x, y, z) -> cos(x * y * z))
    g = spherefun((x, y, z) -> mpower(cos(x * y * z), cos(x * y * z)))
    @test mnorm(sample(f .^ f, 100, 100) - sample(g, 100, 100)) < tol
end

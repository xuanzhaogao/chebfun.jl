# Port of tests/spherefun/test_power.m
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: mnorm, mpower
@testset "spherefun/power" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = spherefun((x, y, z) -> z)
    g = spherefun((x, y, z) -> z^2)
    @test mnorm(sample(f, 100, 100) .^ 2 - sample(g, 100, 100), Inf) < tol
    f = spherefun((x, y, z) -> cos(x * y * z))
    g = spherefun((x, y, z) -> mpower(cos(x * y * z), cos(x * y * z)))
    @test mnorm(sample(f .^ f, 100, 100) - sample(g, 100, 100)) < tol
end

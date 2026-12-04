# Port of tests/diskfun/test_power.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/power" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = diskfun((x, y) -> x)
    g = diskfun((x, y) -> x^2)
    @test opnorm(sample(f, 100, 100) .^ 2 - sample(g, 100, 100), Inf) < tol
    # Another example:
    f = diskfun((x, y) -> cos(x * y))
    g = diskfun((x, y) -> cos(x * y)^cos(x * y))
    @test opnorm(sample(f .^ f, 100, 100) - sample(g, 100, 100)) < tol
end

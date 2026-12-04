# Port of tests/diskfunv/test_curl.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfunv/curl" begin
    tol = 2e3 * chebfunpref().cheb2Prefs.chebfun2eps
    # Check curl of an empty diskfunv is an empty diskfunv.
    u = diskfunv()
    f = curl(u)
    @test isempty(f) & (f isa DiskFunv)
    # Check curl of a diskfunv is a diskfun.
    u = diskfunv((t, r) -> r * cos(t), (t, r) -> r * sin(t), "polar")
    f = curl(u)
    @test f isa DiskFun
    # Check definition:
    F = diskfunv((x, y) -> cos(x), (x, y) -> sin(y))
    curlF = diff(F(2), 1, 1) - diff(F(1), 2, 1)
    @test norm(curlF - curl(F)) < tol
    # Check curl of the zero field is zero
    f = diskfun((x, y) -> 0 * x)
    u = diskfunv(f, f)
    @test norm(curl(u)) < tol
    # Check curl of gradient field should be zero
    f = diskfun((x, y) -> cos(x + y^2) + sin(y) + y)
    F = gradient(f)
    @test norm(curl(F)) < 1e3 * tol
end

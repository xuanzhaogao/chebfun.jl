# Port of tests/diskfunv/test_dot.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfunv/dot" begin
    tol = 10 * chebfunpref().cheb2Prefs.chebfun2eps
    # Test dot product of empty diskfunv.
    f = diskfunv()
    g = diskfunv()
    h = dot(f, g)
    @test isempty(h)
    # Check definition:
    F = chebfun2v((x, y) -> cos(x), (x, y) -> sin(y))
    G = chebfun2v((x, y) -> x, (x, y) -> y)
    dotF1 = dot(F, G)
    dotF2 = F' * G
    @test norm(dotF1 - dotF2) < tol
    # Test with diskfun
    u1 = diskfun((x, y) -> x * cos(2 * y))
    u2 = diskfun((x, y) -> y * sin(2 * x))
    u = diskfunv(u1, u2)
    v1 = diskfun((x, y) -> x * y)
    v2 = diskfun((x, y) -> y^2)
    v = diskfunv(v1, v2)
    f = dot(u, v)
    # Same as the dot product
    g = u1 .* v1 + u2 .* v2
    @test norm(g - f) < tol
    # Same as dot product
    g = u' * v
    @test norm(g - f) < tol
end

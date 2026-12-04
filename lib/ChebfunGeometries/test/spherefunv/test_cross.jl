# Port of tests/spherefunv/test_cross.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/cross" begin
    # Test cross product
    tol = 1e3 * chebfunpref().cheb2Prefs.chebfun2eps

    # Test cross product of empty spherefunv.
    f = spherefunv()
    g = spherefunv()
    h = cross(f, g)
    @test isempty(h)

    # Test that the cross product of the same vector valued function is zero.
    f = spherefun((x, y, z) -> cos((x + 0.1) * y * z))
    u = grad(f)
    h = cross(u, u)
    @test norm(h) < tol

    # Test that the cross product of two vector-valued functions tangent to
    # the sphere is normal to the sphere.
    f = spherefun((x, y, z) -> cos((x + 0.1) * y * z))
    u = grad(f)
    g = spherefun((x, y, z) -> sin(y * z))
    v = grad(g)
    w = cross(u, v)
    nrml = spherefunv(spherefun((x, y, z) -> x), spherefun((x, y, z) -> y),
                      spherefun((x, y, z) -> z))
    h = cross(nrml, w)
    @test norm(h) < tol
end

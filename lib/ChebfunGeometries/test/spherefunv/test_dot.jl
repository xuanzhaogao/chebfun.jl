# Port of tests/spherefunv/test_dot.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/dot" begin
    # Test dot product
    tol = 10 * chebfunpref().cheb2Prefs.chebfun2eps

    # Test dot product of empty spherefunv.
    f = spherefunv()
    g = spherefunv()
    h = dot(f, g)
    @test isempty(h)

    # Test that the dot product of two orthogonal vectors is zero.
    f = spherefun((x, y, z) -> cos((x + 0.1) * y * z))
    # Vector field tangent to the sphere
    u = grad(f)
    # Vector field normal to the sphere
    nrml = spherefunv(spherefun((x, y, z) -> x), spherefun((x, y, z) -> y),
                      spherefun((x, y, z) -> z))
    h = dot(u, nrml)
    @test norm(h, Inf) < tol

    # Test that the dot product gives the correct result
    u1 = spherefun((x, y, z) -> x * z * cos(2 * y))
    u2 = spherefun((x, y, z) -> y * z * sin(2 * x))
    u3 = spherefun((x, y, z) -> exp(x * y * z))
    u = spherefunv(u1, u2, u3)
    v1 = spherefun((x, y, z) -> x * y)
    v2 = spherefun((x, y, z) -> y * z)
    v3 = spherefun((x, y, z) -> z * x)
    v = spherefunv(v1, v2, v3)
    f = dot(u, v)
    # Same as the dot product
    g = u1 .* v1 + u2 .* v2 + u3 .* v3
    @test norm(g - f) < tol

    # Same as dot product
    g = u' * v
    @test norm(g - f) < tol
end

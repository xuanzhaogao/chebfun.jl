# Port of tests/spherefunv/test_tangentnormal.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/tangentnormal" begin
    # Test the tangent and normal functions
    tol = 1e2 * chebfunpref().cheb2Prefs.chebfun2eps

    # Define a vector normal to the sphere
    f = spherefun((x, y, z) -> x)
    g = spherefun((x, y, z) -> y)
    h = spherefun((x, y, z) -> z)
    u = spherefunv(f, g, h)

    # Check that projection of this vector in the normal direction just
    # returns exactly this vector.
    nu = normal(u)
    @test norm(u - nu) < tol

    # Check that projection of this vector onto the tangent space of the
    # sphere gives zero.
    tu = tangent(u)
    @test norm(tu) < tol

    # Generate a vector field tangent the sphere
    f = spherefun((x, y, z) -> cos(2 * pi * x * y * z))
    u = grad(f)

    # Check that projection of this vector onto the tangent space of the
    # sphere gives this vector field back.
    tu = tangent(u)
    @test norm(u - tu) < tol

    # Check that projection of this vector in the normal direction just
    # returns exactly this vector.
    nu = normal(u)
    @test norm(nu) < tol

    # Check that unormal returns the unit normal vector field to the sphere.
    f = spherefun((x, y, z) -> x)
    g = spherefun((x, y, z) -> y)
    h = spherefun((x, y, z) -> z)
    u = spherefunv(f, g, h)
    un = spherefunv_unormal()
    @test norm(u - un) < tol
end

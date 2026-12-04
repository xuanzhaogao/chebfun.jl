# Port of tests/spherefunv/test_vort.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/vort" begin
    # Test vorticity
    tol = 2e3 * chebfunpref().cheb2Prefs.chebfun2eps

    # Check vorticity of an empty spherefunv is an empty spherefun.
    u = spherefunv()
    f = vort(u)
    @test isempty(f) & (f isa SphereFun)

    # Check vorticity of a spherefunv is a spherefun.
    u = spherefunv_unormal()
    f = vort(u)
    @test f isa SphereFun

    # Check vorticity of the zero field is zero
    f = spherefun((x, y, z) -> 0 * x)
    u = spherefunv(f, f, f)
    @test norm(vort(u), Inf) < tol

    #
    # Check vorticity of a non-zero field gives the correct result
    #

    # Example 1
    f = spherefun((x, y, z) -> (x - y) * y + z^2)
    g = spherefun((x, y, z) -> (y - x) * x + z^2)
    h = spherefun((x, y, z) -> -(x + y) * z)
    u = spherefunv(f, g, h)
    vortu = vort(u)
    # Exact vorticity
    exact = spherefun((x, y, z) -> -6 * (x - y) * z)
    @test norm(vortu - exact, Inf) < tol

    # Example 2
    f = spherefun((x, y, z) -> -4 * y * sin(4 * z))
    g = spherefun((x, y, z) -> 4 * x * sin(4 * z))
    h = spherefun((x, y, z) -> 0 * x)
    u = spherefunv(f, g, h)
    vortu = vort(u)
    # Exact vorticity
    exact = spherefun((x, y, z) -> -8 * (2 * (1 - z^2) * cos(4 * z) - z * sin(4 * z)))
    @test norm(vortu - exact, Inf) < 100 * tol

    # Example 3
    f = spherefun((x, y, z) -> 0 * x)
    g = spherefun((x, y, z) -> -4 * z * sin(4 * x))
    h = spherefun((x, y, z) -> 4 * y * sin(4 * x))
    u = spherefunv(f, g, h)
    vortu = vort(u)
    # Exact vorticity
    exact = spherefun((x, y, z) -> -8 * (2 * (1 - x^2) * cos(4 * x) - x * sin(4 * x)))
    @test norm(vortu - exact, Inf) < 100 * tol

    # Example 4
    f = spherefun((x, y, z) -> 4 * z * sin(4 * y))
    g = spherefun((x, y, z) -> 0 * x)
    h = spherefun((x, y, z) -> -4 * x * sin(4 * y))
    u = spherefunv(f, g, h)
    vortu = vort(u)
    # Exact vorticity
    exact = spherefun((x, y, z) -> -8 * (2 * (1 - y^2) * cos(4 * y) - y * sin(4 * y)))
    @test norm(vortu - exact, Inf) < 100 * tol

    # Check that the vort and vorticity give the same result.
    vorticityu = vorticity(u)
    @test isequal(vortu, vorticityu)
end

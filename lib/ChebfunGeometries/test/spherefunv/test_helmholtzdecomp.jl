# Port of tests/spherefunv/test_helmholtzdecomp.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/helmholtzdecomp" begin
    # Test spherefunv/helmholtzdecomp code:
    tol = 1e5 * chebfunpref().cheb2Prefs.chebfun2eps

    f = spherefunv((x, y, z) -> cos(x * y * z), (x, y, z) -> sin(x + 0.1 * y + 5 * z^2),
                   (x, y, z) -> x * y * z)
    f = tangent(f)
    u, v = helmholtzdecomp(f)
    @test norm(f - grad(u) - curl(v)) < tol

    f = spherefunv((x, y, z) -> sin((x - 0.1) * y * z), (x, y, z) -> cos(x + 0.50 * y - 1 * z^2),
                   (x, y, z) -> -x * y^2 * z)
    f = tangent(f)
    u, v = helmholtzdecomp(f)
    @test norm(f - grad(u) - curl(v)) < tol

    f = spherefunv((x, y, z) -> sin((x - 0.1) * y * z), (x, y, z) -> 1 + 0 * x,
                   (x, y, z) -> 0 * x)
    f = tangent(f)
    u, v = helmholtzdecomp(f)
    @test norm(f - grad(u) - curl(v)) < tol

    # Check empty spherefunv:
    u, v = helmholtzdecomp(spherefunv())
    @test isempty(u) && isempty(v)
end

# Port of tests/spherefunv/test_vectorRelations.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/vectorRelations" begin
    # Test Vector calculus relations, div, cross, curl.
    tol = 3e3 * chebfunpref().cheb2Prefs.chebfun2eps

    f = spherefun((x, y, z) -> cos((x + 0.1) * y * z))

    # Div of gradient field is laplacian:
    @test norm(div(grad(f)) - laplacian(f), Inf) < tol

    # Div of curl is zero:
    @test norm(div(curl(f)), Inf) < tol

    # Vort of a gradient field is zero:
    @test norm(vort(grad(f)), Inf) < tol
end

# Port of tests/spherefunv/test_empty.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/empty" begin
    # For empty spherfunv objects, does each command deal with them
    # appropriately?

    # Check that the spherefunv commands work for empty Spherefunv objects.
    F = spherefunv()
    pass = try
        cross(F, F)
        transpose(F)
        curl(F)
        divergence(F)
        dot(F, F)
        F(1, 1)
        isempty(F)
        F - F
        F .* F
        norm(F)
        F + F
        F .^ 2
        F * F
        F'
        vorticity(F)
        normal(F)
        true
    catch
        false
    end
    @test pass
end

# Port of tests/diskfunv/test_empty.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfunv/empty" begin
    # Check that the diskfunv commands work for empty diskfunv objects.
    F = diskfunv()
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
        true
    catch
        false
    end
    @test pass
end

# Port of tests/chebfun2v/test_empty.m
# For empty chebfun2v objects, does each command deal with them
# appropriately?
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/empty" begin
    # Check that the chebfun2v commands work for empty Chebfun2v objects.
    F = chebfun2v()
    pass = try
        conj(F)
        cross(F, F)
        transpose(F)
        curl(F)
        divergence(F)
        dot(F, F)
        F(1, 1)
        imag(F)
        isempty(F)
        laplacian(F)
        F - F
        F .* F
        norm(F)
        F + F
        F .^ 2
        real(F)
        roots(F)
        F * F
        F'
        true
    catch
        false
    end
    @test pass
end

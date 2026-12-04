# Port of tests/chebfun3v/test_empty.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/empty" begin
    # Does each Chebfun3v command deal with empty inputs appropriately?
    F = chebfun3v()
    pass = try
        conj(F)
        cross(F, F)
        transpose(F)
        curl(F)
        divergence(F)
        dot(F, F)
        F(1, 1, 1)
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

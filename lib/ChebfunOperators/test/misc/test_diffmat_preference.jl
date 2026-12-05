# Check 6 of tests/misc/test_diffmat.m.
using ChebfunCore: diffmat, chebcolloc2_diffmat, mnorm
using ChebfunOperators: chebcolloc1, cheboppref, cheboppref_setDefaults
using Test

@testset "diffmat with first-kind operator preference" begin
    prior = cheboppref()
    try
        cheboppref_setDefaults("discretization", chebcolloc1)
        @test mnorm(diffmat(5, 3) - chebcolloc2_diffmat(5, 3)) < 1e-10
    finally
        cheboppref_setDefaults(prior)
    end
end

using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Test

@testset "spinopsphere/scaled Laplacian" begin
    S = spinopsphere([0, 0.04])
    S.lin = u -> 0.25 * lap(u)
    reference = discretize(S, 16)
    S.lin = u -> lap(0.25 * u)
    @test discretize(S, 16) == reference
    S.lin = u -> -lap(-u / 4)
    @test discretize(S, 16) == reference
end

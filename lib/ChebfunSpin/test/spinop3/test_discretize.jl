using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Test

@testset "spinop3/scaled Laplacian" begin
    S = spinop3([0, 2*pi, 0, 2*pi, 0, 2*pi], [0, 0.04])
    S.lin = u -> 0.25 * lap(u)
    reference = discretize(S, 16)
    S.lin = u -> lap(0.25 * u)
    @test discretize(S, 16) == reference
    S.lin = u -> laplacian(u .* 0.25)
    @test discretize(S, 16) == reference
end

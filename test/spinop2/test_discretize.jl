using Chebfun, Test

@testset "spinop2/scaled Laplacian" begin
    S = spinop2([0, 2*pi, 0, 2*pi], [0, 0.04])
    S.lin = u -> 0.25 * lap(u)
    reference = discretize(S, 16)
    S.lin = u -> lap(0.25 * u)
    L, Nc = discretize(S, 16)
    @test (L, Nc) == reference
    @test L[2, 2] == -0.5

    S.nonlin = u -> 0 * u
    S.init = chebfun2((x, y) -> sin(x) * sin(y), S.domain, "trig")
    u = spin2(S, 16, 0.01, "plot", "off")
    @test u(0.5, 0.5) ≈ exp(-0.5 * 0.04) * sin(0.5)^2 atol=10eps() rtol=0
end

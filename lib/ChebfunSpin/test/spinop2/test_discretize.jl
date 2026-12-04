using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Test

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

@testset "spinop2/composed Laplacians" begin
    S = spinop2([0, 2*pi, 0, 2*pi], [0, 0.04])
    S.lin = u -> lap(u)
    L, _ = discretize(S, 16)

    # MATLAB removes each lap call and substitutes 1 for u in the first-order coefficient.
    S.lin = u -> lap(u + u)
    @test first(discretize(S, 16)) == 2 * L

    S.lin = u -> lap(lap(u))
    @test first(discretize(S, 16)) == L

    S.lin = u -> lap((u + u) - (+u))
    @test first(discretize(S, 16)) == L
end

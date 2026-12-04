# Port of tests/spinop3/test_spin3.m.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Random, Test
using ChebfunCore: tensorGrid

@testset "spinop3/spin3" begin
    tol = 1e-2

    Random.seed!(0)
    S = spinop3("GL")
    S.tspan = S.tspan / 10
    N, dt = 32, 1e-1
    rng = copy(Random.default_rng())
    u = spin3(S, N, dt, "plot", "off")
    copy!(Random.default_rng(), rng)
    v = spin3(S, N, dt / 2, "plot", "off")

    xx, yy, zz = tensorGrid(TrigTech, [20, 20, 20], S.domain)
    scale = maximum(abs, v(xx, yy, zz))
    @test maximum(abs, u(xx, yy, zz) - v(xx, yy, zz)) / scale < tol
end

# Port of tests/spinop2/test_spin2.m.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Random, Test
using ChebfunCore: linspace

@testset "spinop2/spin2" begin
    tol = 1e-4

    Random.seed!(0)
    S = spinop2("GL")
    S.tspan = S.tspan / 10
    N, dt = 128, 1e-1
    rng = copy(Random.default_rng())
    u = spin2(S, N, dt, "plot", "off")
    copy!(Random.default_rng(), rng)
    v = spin2(S, N, dt / 2, "plot", "off")

    dom = S.domain
    x = linspace(dom[1], dom[2], 50)
    xx = [a for b in x, a in x]
    yy = [b for b in x, a in x]
    scale = maximum(abs, v(xx, yy))
    @test maximum(abs, u(xx, yy) - v(xx, yy)) / scale < tol
end

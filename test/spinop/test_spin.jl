# Port of tests/spinop/test_spin.m.
using Chebfun, LinearAlgebra, Test

@testset "spinop/spin" begin
    tol = 1e-6

    S = spinop("AC")
    N, dt = 256, 1e-1
    u = spin(S, N, dt, "plot", "off")
    v = spin(S, N, dt / 2, "plot", "off")
    @test norm(u - v, Inf) / norm(v, Inf) < tol

    S = spinop("CH")
    N, dt = 256, 2e-2
    u = spin(S, N, dt, "plot", "off")
    v = spin(S, N, dt / 2, "plot", "off")
    @test norm(u - v, Inf) / norm(v, Inf) < tol
end

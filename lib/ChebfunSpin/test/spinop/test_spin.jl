# Port of tests/spinop/test_spin.m.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, LinearAlgebra, Test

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

@testset "spinop/qualified nonlinear differentiation" begin
    S = spinop([0, 2*pi], [0, 0.04])
    S.lin = u -> diff(u, 2)
    S.init = chebfun(sin, S.domain, "trig")
    S.nonlin = u -> diff(u.^2, 2)
    N, dt = 16, 0.01
    ref = spin(S, N, dt, "plot", "off")
    x = trigpts(N, S.domain)

    for (name, op) in (("Base", u -> Base.diff(u.^2, 2)),
                       ("Chebfun", u -> Base.diff(u.^2, 2)))
        @testset "$name.diff" begin
            S.nonlin = op
            @test last(discretize(S, N))[2] == -1.0
            @test spin(S, N, dt, "plot", "off")(x) == ref(x)
        end
    end
end

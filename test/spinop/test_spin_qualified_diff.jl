using Chebfun, Test

@testset "spinop/qualified nonlinear differentiation" begin
    S = spinop([0, 2*pi], [0, 0.04])
    S.lin = u -> diff(u, 2)
    S.init = chebfun(sin, S.domain, "trig")
    S.nonlin = u -> diff(u.^2, 2)
    N, dt = 16, 0.01
    ref = spin(S, N, dt, "plot", "off")
    x = trigpts(N, S.domain)

    @testset "Chebfun.diff" begin
        S.nonlin = u -> Chebfun.diff(u.^2, 2)
        @test last(discretize(S, N))[2] == -1.0
        @test spin(S, N, dt, "plot", "off")(x) == ref(x)
    end
end

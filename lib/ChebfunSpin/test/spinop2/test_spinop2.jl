# Port of tests/spinop2/test_spinop2.m.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Test

@testset "spinop2/constructor" begin
    S = spinop2("GL")
    N = S.nonlin
    u = [1.0 2.0im; 3.0im 4.0]
    # Julia closures lack the source strings checked by MATLAB.
    @test N(u) == u - (1 + 1.5im) * u .* abs.(u).^2

    dom, tspan = [0, 2*pi, 0, 2*pi], [0, 1]
    S = spinop2(dom, tspan)
    @test vec(S.domain) == dom
    @test vec(S.tspan) == tspan
    @test S.domain[[2, 4]] == [2*pi, 2*pi]
end

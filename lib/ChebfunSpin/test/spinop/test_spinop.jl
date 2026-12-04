# Port of tests/spinop/test_spinop.m.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Test

@testset "spinop/constructor" begin
    S = spinop("ks")
    L = S.lin
    u = chebfun(x -> cos(x / 16) * (1 + sin(x / 16)), S.domain, "trig")
    # Julia closures lack the source strings checked by MATLAB.
    @test isequal(L(u), -diff(u, 2) - diff(u, 4))

    dom, tspan = [0, 2*pi], [0, 1]
    S = spinop(dom, tspan)
    @test vec(S.domain) == dom
    @test vec(S.tspan) == tspan
    @test S.domain[2] == 2*pi
end

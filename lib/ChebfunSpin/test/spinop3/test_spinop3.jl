# Port of tests/spinop3/test_spinop3.m.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Test

@testset "spinop3/constructor" begin
    S = spinop3("GL")
    N = S.nonlin
    u = reshape(ComplexF64[1, 2im, 3im, 4, 5, 6im, 7im, 8], 2, 2, 2)
    # Julia closures lack the source strings checked by MATLAB.
    @test N(u) == u - (1 + 1.5im) * u .* abs.(u).^2

    dom, tspan = [0, 2*pi, 0, 2*pi, 0, 2*pi], [0, 1]
    S = spinop3(dom, tspan)
    @test vec(S.domain) == dom
    @test vec(S.tspan) == tspan
    @test S.domain[[2, 4, 6]] == [2*pi, 2*pi, 2*pi]
end

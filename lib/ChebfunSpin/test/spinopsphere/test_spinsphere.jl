# Port of tests/spinopsphere/test_spinsphere.m.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Test
using ChebfunCore: linspace, mcosh

@testset "spinopsphere/spinsphere" begin
    tol = 1e-2
    N, dt = 128, 1e-1

    @test begin
        S = spinopsphere("AC")
        S.tspan = S.tspan / 10
        u = spinsphere(S, N, dt, "plot", "off")
        v = spinsphere(S, N, dt / 2, "plot", "off")

        dom = S.domain
        x = linspace(dom[1], dom[2], 50)
        xx = [a for b in x, a in x]
        yy = [b for b in x, a in x]
        scale = maximum(abs, v(xx, yy))
        maximum(abs, u(xx, yy) - v(xx, yy)) / scale < tol
    end

    @test begin
        S = spinopsphere("GL")
        S.tspan = S.tspan / 10
        S.init = spherefun((x, y, z) -> cos(mcosh(x*z) - y))
        u = spinsphere(S, N, dt, "plot", "off")
        v = spinsphere(S, N, dt / 2, "plot", "off")

        dom = S.domain
        x = linspace(dom[1], dom[2], 50)
        xx = [a for b in x, a in x]
        yy = [b for b in x, a in x]
        scale = maximum(abs, v(xx, yy))
        maximum(abs, u(xx, yy) - v(xx, yy)) / scale < tol
    end
end

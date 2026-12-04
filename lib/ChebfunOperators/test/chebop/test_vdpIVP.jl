# Port of tests/chebop/test_vdpIVP.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra
using ChebfunOperators: odeset, ode45, deval

@testset "chebop/vdpIVP" begin
    ## Setup
    vdpFun = mu -> (u -> diff(u, 2) - mu .* (1 - u .^ 2) .* diff(u) + u)
    dom = [0, 10]
    bcFun = u -> [u - 2; diff(u)]
    opts = odeset("AbsTol", 1e5 * eps(), "RelTol", 100 * eps())
    tol = 1e-10
    # MATLAB's demo functions vdp1 and vdp1000:
    vdp1 = (t, y) -> [y[2]; (1 - y[1]^2) * y[2] - y[1]]
    vdp1000 = (t, y) -> [y[2]; 1000 * (1 - y[1]^2) * y[2] - y[1]]

    ## Solve with CHEBOPs, compare with standard MATLAB, mu = 1
    N = chebop(vdpFun(1), dom)
    N.lbc = bcFun
    u = N \ 0
    uend = u(dom[end])
    sol = ode45(vdp1, dom, [2.0, 0.0], opts)
    yend = deval(sol, dom[end]); yend = yend[1]
    @test abs(uend - yend) < tol

    ## Solve with CHEBOPs, compare with standard MATLAB, mu = 1000
    N = chebop(vdpFun(1000), dom)
    N.lbc = bcFun
    u = N \ 0
    uend = u(dom[end])
    sol = ode45(vdp1000, dom, [2.0, 0.0], opts)
    yend = deval(sol, dom[end]); yend = yend[1]
    @test abs(uend - yend) < tol
end

# Port of tests/spinscheme/test_startMultistep.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Test, LinearAlgebra

@testset "spinscheme/startMultistep" begin
    tol = 1e-10

    S = spinop("KDV")
    dt = 1e-7
    N = 256
    S.tspan = [0, 10*dt]
    umulti = spin(S, N, dt, "plot", "off", "scheme", "pecec736")
    u = spin(S, N, dt, "plot", "off", "scheme", "etdrk4")
    @test norm(u - umulti, Inf) / norm(u, Inf) < tol

    S = spinop2("GS")
    dt = 1e-2
    N = 64
    S.tspan = [0, 10*dt]
    u = spin2(S, N, dt, "plot", "off", "scheme", "etdrk4")
    umulti = spin2(S, N, dt, "plot", "off", "scheme", "pecec736")
    @test norm(u - umulti, Inf) / norm(u, Inf) < tol

    if isdefined(ChebfunGeometries, :spherefun)
        S = spinopsphere("AC")
        dt = 5e-4
        N = 128
        S.tspan = [0, 10*dt]
        u = spinsphere(S, N, dt, "plot", "off", "scheme", "lirk4")
        umulti = spinsphere(S, N, dt, "plot", "off", "scheme", "imexbdf4")
        @test norm(u - umulti, Inf) / norm(u, Inf) < tol
    else
        @test_broken false # needs spherefun
    end
end

# Port of tests/chebfun/test_ivp.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebfun/ivp" begin
    # Van der Pol equation with mu = 1 (MATLAB's vdp1):
    vdp1 = (t, y) -> [y[2]; (1 - y[1]^2) * y[2] - y[1]]

    # Test the CHEBFUN ODE solvers against MATLAB's (here: the ODE solvers of
    # the odesolvers component):
    t, y = chebfun_ode15s(vdp1, [0, 5], [2; 0]; nargout = 2)   # CHEBFUN solution
    tm, ym = ode15s(vdp1, [0, 5], [2; 0]; nargout = 2)         # Matlab's solution
    @test maximum(abs.(ym - feval(y, tm))) < 2e-2

    t, y = chebfun_ode45(vdp1, [0, 5], [2; 0]; nargout = 2)
    tm, ym = ode45(vdp1, [0, 5], [2; 0]; nargout = 2)
    @test maximum(abs.(ym - feval(y, tm))) < 1e-2

    opts = odeset("RelTol", 1e-6)
    t, y = chebfun_ode113(vdp1, [0, 20], [2; 0], opts; nargout = 2)
    tm, ym = ode113(vdp1, [0, 20], [2; 0], opts; nargout = 2)
    @test maximum(abs.(ym - feval(y, tm))) < 1e-5

    @test begin
        _, y78 = chebfun_ode78(vdp1, [0, 20], [2; 0], opts; nargout = 2)
        tm78, ym78 = ChebfunOperators.ode78(vdp1, [0, 20], [2; 0], opts; nargout = 2)
        maximum(abs.(ym78 - feval(y78, tm78))) < 1e-5
    end
    @test begin
        _, y89 = chebfun_ode89(vdp1, [0, 20], [2; 0], opts; nargout = 2)
        tm89, ym89 = ChebfunOperators.ode89(vdp1, [0, 20], [2; 0], opts; nargout = 2)
        maximum(abs.(ym89 - feval(y89, tm89))) < 1e-5
    end

    # Complex problem:
    f = (x, u) -> 1im * u
    d = [0, 1]
    soln = exp(1im)

    y = chebfun_ode15s(f, d, 1)
    @test abs(y(1) - soln) < 2e-2

    y = chebfun_ode45(f, d, 1)
    @test abs(y(1) - soln) < 2e-2

    y = chebfun_ode113(f, d, 1)
    @test abs(y(1) - soln) < 2e-2

    @test abs(chebfun_ode78(f, d, 1)(1) - soln) < 2e-2
    @test abs(chebfun_ode89(f, d, 1)(1) - soln) < 2e-2
end

@testset "chebfun/ivp late complex RHS" begin
    f = (t, y) -> t <= 0.5 ? 1.0 : 1 + im * (t - 0.5)^3
    opts = odeset("RelTol", 1e-11, "AbsTol", 1e-13)
    q = [0.0, 0.25, 0.75, 1.0]
    exact = q .+ im .* max.(q .- 0.5, 0).^4 ./ 4
    for wrapper in (chebfun_ode78, chebfun_ode89)
        y = wrapper(f, [0, 1], 0, opts)
        @test vec(feval(y, q)) ≈ exact atol = 2e-9 rtol = 0
    end
end

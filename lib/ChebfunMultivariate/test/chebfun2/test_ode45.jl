using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_ode45.m
@testset "chebfun2/ode45" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps         # TODO: This isn't used.
    # Event handling function. Stop Chebfun2's ODE45 when the ball bounces.
    function p1Event1(t, y)
        value = y[1] - y[3]
        isTerminal = 1
        direction = 0
        return value, isTerminal, direction
    end
    # Trivial check for ODE45 for now:
    t0 = 0
    Tend = 30
    F = chebfun2v((h, hp) -> hp, (h, hp) -> -1 - 0.01 * hp, (h, hp) -> 1 + 0 * h, [0, 30, 0, 2])
    u0 = [2, 0, 0]  # u0 = [h(0) h'(0) x(0)]
    options = odeset("RelTol", 100 * eps(), "events", p1Event1)
    T, Y = ode45(F, [t0, Tend], u0, options; nargout = 2)
    @test norm(Y(0, 1) - u0[1]) < 1e-3 # TODO: This weems loose.
    # The following fails if ode45 does not ensure the trajectory staying the
    # domain of the chebfun2v.
    pass = true
    try
        g = chebfun2v((x, y) -> x, (x, y) -> y)   # identity chebfun2v
        A = [2 -2; 0 1]                    # matrix of the system and eigenvalues
        G = A * g
        T = [0, 1]                  # phase plane and time interval
        initvals = [0.1 0.05; -0.1 -0.05; -0.1 -0.05; -0.1 0; 0.1 0]
        for k in 1:size(initvals, 1)
            ignored, y = ode45(G, T, initvals[k, :]; nargout = 2)
        end
        initvals = [0.1 0.1; -0.1 -0.1]
        for k in 1:size(initvals, 1)
            ignored, y = ode45(G, 2 * T / 3, initvals[k, :]; nargout = 2)
        end
    catch
        pass = false
    end
    @test pass
end

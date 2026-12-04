# Port of tests/chebfun/test_bvp5c.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebfun/bvp5c" begin
    pref = chebfunpref()

    # MATLAB's twoode / twobc example:
    twoode = (x, y) -> [y[2]; -abs(y[1])]
    twobc = (ya, yb) -> [ya[1]; yb[1] + 2]

    d = [0, 4]
    y0 = chebfun([1 0], d, pref)
    solinit = bvpinit([0, 1, 2, 3, 4], [1, 0])

    # Test bvp5c using default tolerance (RelTol = 1e-3)
    y = bvp5c(twoode, twobc, y0)          # Chebfun solution
    sol = bvp5c(twoode, twobc, solinit)   # Matlab's solution
    @test maximum(abs.(permutedims(sol.y) - feval(y, vec(sol.x)))) < 2e-2

    # Test a BVP with an unknown parameter (Mathieu's equation, MATLAB's
    # mat4bvp example).
    tol = 1e-4
    p_true = 17.096591689705100
    sol1_true = [-0.703689352093852 1.033088348257337]

    q = 5
    lambda = 15

    # (The parameters are passed to the ODE function as a vector.)
    mat4ode = (x, y, lambda) -> [y[2]; -(lambda[1] - 2 * q * cos(2 * x)) * y[1]]
    mat4bc = (ya, yb, lambda) -> [ya[2]; yb[2]; ya[1] - 1]
    mat4init = x -> [cos(4 * x), -4 * sin(4 * x)]

    opts = odeset("AbsTol", 1e-5, "RelTol", 1e-5)
    solinit = bvpinit(ChebfunCore.linspace(0, pi, 10), mat4init, lambda)
    solinit = chebfun(mat4init, [0, pi])

    sol, p = bvp5c(mat4ode, mat4bc, solinit, lambda, opts; nargout = 2)
    sol1 = feval(sol, 1)
    @test norm(vec(sol1 - sol1_true), Inf) < tol
    @test abs(p[1] - p_true) < tol
end

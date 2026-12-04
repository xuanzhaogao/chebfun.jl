# Port of tests/chebop/test_undampedNewton.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/undampedNewton" begin
    # Test what happens when we turn off damping in Newton
    # This test tries to solve steady state Allen-Cahn using undamped Newton
    # iteration.
    pref = cheboppref()

    # Turn off damping
    pref.damping = false

    ## Setup and solve
    dom = [0, 10]
    x = chebfun(x -> x, dom)
    f = sin(x)
    N = chebop(u -> diff(u, 2) + u - u .^ 3, dom, 1, -1)
    u = solvebvp(N, f, pref)

    # Happy?
    err = norm(N(u) - f)
    @test err < 1e-8
end

# Port of tests/chebop/test_wronskian.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/wronskian" begin
    # Choose a tolerance:
    tol = 1e-11

    # Check different input styles for a simple problem:
    op = (x, u) -> diff(u, 2) + (u)
    L = chebop(op, [-pi, pi])
    x = chebfun(x -> x, [-pi, pi])
    w = wronskian(L, cos(x), sin(x))
    @test norm(w - 1, Inf) < tol
    w = wronskian(L, [cos(x) sin(x)])
    @test norm(w - 1, Inf) < tol
    w = wronskian(L, chebmatrix(Any[cos(x) sin(x)]))   # MATLAB chebmatrix({cos(x), sin(x)})
    @test norm(w - 1, Inf) < tol

    # A slightly harder problem:
    op = u -> diff(u, 2) + 4 * diff(u) - 5 * u
    dom = [0, 5]
    L = chebop(op, dom)
    x = chebfun(x -> x, dom)
    g = exp(x)
    f = exp(-5 * x)
    w = wronskian(L, f, g)
    # Compare with the exact wronskian:
    @test norm(w - 6 * exp(-4 * x), Inf) < tol
end

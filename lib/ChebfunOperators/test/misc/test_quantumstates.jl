# Port of tests/misc/test_quantumstates.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "misc/quantumstates" begin
    V = chebfun(zero, [-1, 1])
    @test quantumstates(V, 2) ≈ (0.1 * pi / 2)^2 .* [1, 4]

    dom = [-3, 3]   # Domain
    x = chebfun(x -> x, dom)

    V = x .^ 2      # Potential, harmonic oscillator
    efuns, evals = quantumstates(V, "noplot"; nargout = 2)
    D = diag(evals)
    err = norm(diff(D) .- 0.2)
    @test err < 1e-12

    h = 0.24
    V = 0.1 * abs(x - 2)
    n = 6
    efuns, evals = quantumstates(V, n, h, "noplot"; nargout = 2)
    efuns = horzcat(efuns.blocks[1:n]...)
    op = u -> -h^2 * diff(u, 2) + repmat(V, 1, n) .* u
    err = norm(op(efuns) - efuns * evals)
    @test err < 5e-8

    V = chebfun("sin(pi*x/2)^2", "trig")
    U, D = quantumstates(V, "noplot"; nargout = 2)
    e = diag(D)
    @test abs(e[3] - 0.68934055) < 1e-3
    @test isPeriodicTech(U[1])
end

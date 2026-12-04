# Port of tests/chebop/test_pantograph.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/pantograph" begin
    tol = 1e-10

    pref = cheboppref()
    pref.discretization = "values"

    # Test 1:
    x = chebfun(x -> x, [0, 2])
    N = chebop((x, u) -> diff(u, 2) - u(x / 2), [0, 2])
    N.lbc = 0; N.rbc = 1
    u = N \ 0
    @test norm(diff(u, 2) - u(x / 2)) < tol

    # Test 2:
    N = chebop((x, u) -> diff(u, 2) - u(u), [0, 2])
    N.lbc = 0; N.rbc = 1
    u = N \ 0
    @test norm(diff(u, 2) - u(u)) < tol

    # Test 3:
    x = chebfun(x -> x, [0, 2])
    N = chebop((x, u) -> diff(u, 2) - u(0.5 * diff(u)), [0, 2])
    N.lbc = 0; N.rbc = 1
    u = N \ 0
    @test norm(diff(u, 2) - u(0.5 * diff(u))) < tol

    # Test 4
    # (MATLAB x*u^2 is vectorized by the chebop and is times() for chebfuns.)
    N = chebop((x, u) -> diff(u, 2) - u(x .* u .^ 2), [0, 2])
    N.lbc = 0.1; N.rbc = 1
    u = N \ 0
    @test norm(diff(u, 2) - u(x .* u .^ 2)) < 100 * tol
end

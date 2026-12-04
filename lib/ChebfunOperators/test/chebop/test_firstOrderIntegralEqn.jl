# Port of tests/chebop/test_firstOrderIntegralEqn.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/firstOrderIntegralEqn" begin
    ## Setup, testing a first order integral equation
    d = [0, 5]
    L = chebop(u -> diff(u) + 2 * u + 5 * cumsum(u), d)

    ## Two different ways of specifying the LBC, should give the same results:
    L.lbc = 0
    u1 = L \ 1

    L.lbc = nothing
    L.bc = (x, u) -> u(0)
    u2 = L \ 1

    ## Did we get the same solution?
    @test norm(u1 - u2) == 0

    ## sum instead of cumsum, rbc
    L = chebop((x, u) -> diff(u) + 2 * sum((5 - x) .* sin(x) .* u), d)
    x = chebfun(x -> x, L.domain)
    L.rbc = 1
    rhs = sin(pi * x)
    u = L \ rhs
    # (MATLAB u(end) = value at the right endpoint.)
    @test (norm(L * u - rhs, Inf) < 1e-10) && (feval(u, "end") - 1 < 1e-10)
end

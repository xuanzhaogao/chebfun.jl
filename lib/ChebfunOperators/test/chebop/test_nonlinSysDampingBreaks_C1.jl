# Port of tests/chebop/test_nonlinSysDampingBreaks_C1.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/nonlinSysDampingBreaks_C1" begin
    # Test 2x2 system (sin/cos) where damping is required
    # Asgeir Birkisson, May 2014.
    pref = cheboppref()

    tol = 1e-10

    ## Piecewise:
    d = [-pi, 0, pi]
    x = chebfun(x -> x, d)
    f = [0 * x; 0 * x]

    ## CHEBCOLLOC1
    pref.discretization = chebcolloc1

    A = chebop((x, u, v) -> [u - diff(v, 2); diff(u, 2) + cos(v)], d)
    A.lbc = (u, v) -> [u - 1 / 2; v + 1 / 4]
    A.rbc = (u, v) -> [v - 1 / 4; u + 1 / 2]

    u1, u2, info = solvebvp(A, f, pref; nargout = 3)

    # Want to check BCs as well.
    bcFunLeft = chebfun(A.lbc(u1, u2))
    bcFunRight = chebfun(A.rbc(u1, u2))

    # And check that we're continuous over breakpoint
    u1jump = jump(u1, 0)
    u2jump = jump(u2, 0)

    @test abs(info.error) < tol
    @test norm(bcFunLeft(d[1])) < tol && norm(bcFunRight(d[end])) < tol
    @test norm(u1jump) < tol && norm(u2jump) < tol
end

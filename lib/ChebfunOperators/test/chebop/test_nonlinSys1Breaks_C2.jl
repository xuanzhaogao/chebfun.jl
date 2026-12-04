# Port of tests/chebop/test_nonlinSys1Breaks_C2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/nonlinSys1Breaks_C2" begin
    # Test 2x2 system (sin/cos). This is pecewiseificaion of the test
    #       test_nonlinearSystem1
    # Asgeir Birkisson, April 2014.
    pref = cheboppref()

    tol = 1e-10

    d = [-pi, 0, pi]
    x = chebfun(x -> x, d)
    f = [0 * x; 0 * x]

    ## Piecewise (chebcolloc2):
    pref.discretization = chebcolloc2

    A = chebop((x, u, v) -> [u - diff(v, 2) + u .^ 2; diff(u) + sin(v)], d)
    A.lbc = (u, v) -> u - 1
    A.rbc = (u, v) -> [v - 1 / 2; diff(v)]

    u = mldivide(A, f, pref)
    u1 = u[1]; u2 = u[2]

    # Want to check BCs as well.
    bcFunLeft = A.lbc(u1, u2)
    bcFunRight = chebfun(A.rbc(u1, u2))

    # And check that we're continuous over breakpoint
    u1jump = jump(u1, 0)
    u2jump = jump(u2, 0)

    @test norm(chebfun(A(x, u1, u2))) < tol
    @test norm(bcFunLeft(d[1])) < tol && norm(bcFunRight(d[end])) < tol
    @test norm(u1jump) < tol && norm(u2jump) < tol
end

# Port of tests/chebop/test_linearSystem1.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/linearSystem1" begin
    # A linear CHEBOP test. This test tests a system of coupled ODEs, both with and
    # without breakpoints in the domain of the CHEBOP. Problems are solved using
    # chebcolloc1, chebcolloc2 and ultraS discretizations.

    # Test 2x2 system (sin/cos)
    # Toby Driscoll (extended by AB)

    # Note: This test is taken from chebop_systemsolve1 in V4.
    pref = cheboppref()

    tol = 1e-10

    ## Smooth domain
    # (MATLAB repeats this block for chebcolloc1, chebcolloc2, ultraS:
    # pass(1:3), pass(4:6), pass(7:9).)
    d = [-pi, pi]
    A = chebop((x, u, v) -> [u - diff(v); diff(u) + v], d)
    A.lbc = (u, v) -> u + 1
    A.rbc = (u, v) -> v
    x = chebfun(x -> x, d)

    for disc in (chebcolloc1, chebcolloc2, ultraS)
        pref.discretization = disc
        u = mldivide(A, 0, pref)
        u1 = u[1]; u2 = u[2]

        # Want to check BCs as well.
        bcFunLeft = A.lbc(u1, u2)
        bcFunRight = A.rbc(u1, u2)

        @test norm(u1 - cos(x), Inf) < 100 * tol
        @test norm(u2 - sin(x), Inf) < 100 * tol
        @test norm(bcFunLeft(d[1])) < tol && norm(bcFunRight(d[end])) < tol
    end

    ## Piecewise
    # (MATLAB repeats this block for chebcolloc1, chebcolloc2, ultraS:
    # pass(10:13), pass(14:17), pass(18:21).)
    A.domain = [-pi, 0, pi]
    for disc in (chebcolloc1, chebcolloc2, ultraS)
        pref.discretization = disc
        u = mldivide(A, 0, pref)
        u1 = u[1]; u2 = u[2]

        # Want to check BCs as well.
        bcFunLeft = A.lbc(u1, u2)
        bcFunRight = A.rbc(u1, u2)
        bcValLeft = bcFunLeft(d[1])
        bcValRight = bcFunRight(d[2])

        # And check that we're continuous over breakpoint
        u1jump = jump(u1, 0)
        u2jump = jump(u2, 0)

        @test norm(u1 - cos(x), Inf) < 2000 * tol
        @test norm(u2 - sin(x), Inf) < 2000 * tol
        @test norm(bcValLeft) < tol && norm(bcValRight) < tol
        @test norm(u1jump) < tol && norm(u2jump) < tol
    end
end

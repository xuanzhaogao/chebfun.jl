# Port of tests/chebop/test_scalarODE.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/scalarODE" begin
    # The basic nonlinear CHEBOP test. This test tests a simple scalar ODE, where no
    # breakpoints occur. It solves the problem using chebcolloc1, chebcolloc2 and ultraS
    # discretizations. The problem solved is simple enough that no damping is
    # required.
    # Asgeir Birkisson, May 2014.

    ## Setup
    dom = [0, pi]
    pref = cheboppref()

    N = chebop(u -> diff(u, 2) + sin(u - 0.2), dom)
    N.lbc = u -> u - 2
    N.rbc = u -> u - 3
    rhs = 0

    ## Try different discretizations
    # Start with chebcolloc2
    pref.discretization = chebcolloc2
    u1, info1 = solvebvp(N, rhs, pref; nargout = 2)

    ## Change to ultraS
    pref.discretization = ultraS
    u2, info2 = solvebvp(N, rhs, pref; nargout = 2)

    ## Change to chebcolloc1
    pref.discretization = chebcolloc1
    u3, info3 = solvebvp(N, rhs, pref; nargout = 2)

    ## Did we pass?
    # To pass, both residuals have to be small, but we should not expect u1 and u2
    # to be identical!
    tol = 1e3 * pref.bvpTol
    @test norm(N(u1)) < tol
    @test norm(N(u2)) < tol
    @test norm(N(u3)) < tol
end

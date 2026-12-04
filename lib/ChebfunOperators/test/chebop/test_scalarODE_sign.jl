# Port of tests/chebop/test_scalarODE_sign.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/scalarODE_sign" begin
    # A nonlinear CHEBOP test. This test tests a scalar ODE, where there is a
    # breakpoint in the domain of the CHEBOP. Furthermore, the operator has a
    # discontinuous coefficient, which will induce a further breakpoint in the
    # solution. The problem is solved using chebcolloc1, chebcolloc2 and ultraS
    # discretizations. The problem solved does not require damping for the Newton
    # iteration to converge.
    # Asgeir Birkisson, May 2014.

    ## Setup
    pref = cheboppref()
    dom = [-1, 0.5, 1]

    N = chebop((x, u) -> diff(u, 2) + sign(x) .* sin(u), dom)
    N.lbc = u -> u - 2
    N.rbc = u -> u - 2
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

    # TODO: This used to be pref.bvpTol. Once we tune the algorithms better, should
    # try to restore it.
    tol = 1e3 * pref.bvpTol
    @test norm(N(u1)) < tol
    @test norm(N(u2)) < tol
    @test norm(N(u3)) < tol
    @test (norm(u1 - u2) != 0) && (norm(u2 - u3) != 0) &&
          (norm(u1 - u3) != 0)
end

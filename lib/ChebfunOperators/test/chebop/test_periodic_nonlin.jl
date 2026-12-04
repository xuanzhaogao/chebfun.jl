# Port of tests/chebop/test_periodic_nonlin.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/periodic_nonlin" begin
    # Test 'periodic' syntax for nonlinear ODEs.
    pref = cheboppref()
    tol = 1e-8

    ## Nonlinear ODE.
    # u'' - sin(u) = cos(2x).

    # Domain.
    dom = [-pi, pi]

    # Define the rhs, and the initial guess.
    f = chebfun(x -> cos(2 * x), dom)
    u0 = f

    # Define the non-linear operator.
    N = chebop(u -> diff(u, 2) - sin(u), dom)

    # Solve using the periodic tag.
    N.bc = "periodic"
    N.init = u0
    pref.discretization = chebcolloc2
    u = solvebvp(N, f, pref)

    # Solve imposing directly the periodic boundary condition.
    N.bc = (x, u) -> [u(dom[2]) - u(dom[1]);
                      feval(diff(u), dom[2]) - feval(diff(u), dom[1])]
    N.init = u0
    v = N \ f

    # Compare.
    @test norm(u - v, Inf) < tol

    ## Test the TRIGCOLLOC class. FIRST ORDER:
    #  u' - u*cos(u) = cos(x), on [-pi pi].

    # Set up domain, rhs f, and initial guesses u0 and v0.
    dom = [-pi, pi]
    f = chebfun(x -> cos(x), dom)
    u0 = f

    # Define the non-linear operator.
    N = chebop(u -> diff(u) - u .* cos(u), dom)
    N.bc = "periodic"
    N.init = u0

    # Solve with TRIGCOLLOC.
    u = N \ f

    @test norm(N * u - f) < tol
    @test abs(u(dom[1]) - u(dom[2])) < tol
    @test get(u.funs[1], "tech") === TrigTech

    ## Test the TRIGCOLLOC class. SECOND ORDER:
    #  u'' - u^2*cos(u) = cos(x), on [-pi pi].

    # Set up domain, rhs f, and initial guesses u0 and v0.
    dom = [-pi, pi]
    f = chebfun(x -> cos(x), dom)
    u0 = f

    # Define the non-linear operator.
    N = chebop(u -> diff(u, 2) - u .^ 2 .* cos(u), dom)
    N.bc = "periodic"
    N.init = u0

    # Solve with TRIGCOLLOC.
    u = N \ f

    @test norm(N * u - f) < tol
    @test abs(u(dom[1]) - u(dom[2])) < tol
    @test abs(feval(diff(u), dom[1]) - feval(diff(u), dom[2])) < tol
    @test get(u.funs[1], "tech") === TrigTech

    ## Test the TRIGSPEC class. SECOND ORDER:
    #  u'' - u^2*cos(u) = cos(x), on [-pi pi].

    # Set up domain, rhs f, and initial guesses u0 and v0.
    dom = [-pi, pi]
    f = chebfun(x -> cos(x), dom)
    u0 = f

    # Define the non-linear operator.
    N = chebop(u -> diff(u, 2) - u .^ 2 .* cos(u), dom)
    N.bc = "periodic"
    N.init = u0

    # Solve with TRIGSPEC.
    pref.discretization = trigspec
    u = solvebvp(N, f, pref)

    @test norm(N * u - f) < 1e3 * tol
    @test abs(u(dom[1]) - u(dom[2])) < tol
    @test abs(feval(diff(u), dom[1]) - feval(diff(u), dom[2])) < tol
    @test get(u.funs[1], "tech") === TrigTech
    @test isreal(u)
end

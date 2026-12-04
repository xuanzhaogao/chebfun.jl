# Port of tests/linop/test_eigsPiecewise.m
# Solve Schrodinger equation with a piecewise well.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/eigsPiecewise" begin
    pref = chebfunpref()

    # Domain, RHS, constants
    d = [-5, 5]
    x = chebfun("x", d)
    h = 0.1
    a = 4
    b = -1
    c = 0.9

    # Primitive operator blocks
    Z, I, diffOp, C, M = linop_primitiveOperators(d)
    z, e, s, r = linop_primitiveFunctionals(d)

    # Build the operator
    L = linop(-h * diffOp^2 + M(a * (sign(x - b) - sign(x - c))))
    L = addbc(L, e(-5), 0)
    L = addbc(L, e(5), 0)

    # v4 results to compare against:
    v4results = [0.055633547864,
                 0.058372224970,
                 0.222492474974,
                 0.233441822781,
                 0.500447687842,
                 0.525062886469]

    prefs = cheboppref()
    err = zeros(6)

    #% Solve with chebcolloc1
    prefs.discretization = chebcolloc1
    V, D = eigs(L, 6, prefs; nargout = 2)
    ev = diag(D)
    err[1] = norm(ev - v4results, Inf)
    # Check that we actually computed eigenfunctions
    err[2] = norm(L * V - V * D)
    #% Solve with chebcolloc2
    prefs.discretization = chebcolloc2
    V, D = eigs(L, 6, prefs; nargout = 2)
    ev = diag(D)
    err[3] = norm(ev - v4results, Inf)
    err[4] = norm(L * V - V * D)

    #% Solve with ultraS
    prefs.discretization = ultraS
    V, D = eigs(L, 6, prefs; nargout = 2)
    ev = diag(D)
    err[5] = norm(ev - v4results, Inf)
    err[6] = norm(L * V - V * D)

    #%
    tol = [1e-10, 5e-8, 1e-10, 5e-8, 1e-10, 5e-8]
    @test all(err .< tol)
end

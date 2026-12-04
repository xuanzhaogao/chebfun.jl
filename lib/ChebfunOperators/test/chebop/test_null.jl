# Port of tests/chebop/test_null.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra
using ChebfunCore: mnorm, eye

@testset "chebop/null" begin
    pref = cheboppref()

    tol = 1e1 * pref.bvpTol
    disc = (chebcolloc1, chebcolloc2, ultraS)

    err = zeros(3, 11)

    for k in 1:3

        pref = cheboppref()
        pref.discretization = disc[k]

        # Test 1:
        N = chebop(u -> diff(u), [0, pi])
        V = null(N, pref)
        err[k, 1] = norm(N(V), 2)           # Check residual.
        @test err[k, 1] < tol
        @test size(V, 2) == 1
        # (only(): V' * V may be a 1x1 matrix in Julia, a scalar in MATLAB.)
        err[k, 3] = abs(only(V' * V) - 1)   # Check orthonormality.
        @test err[k, 3] < tol

        # Test 2:
        N = chebop((x, u) -> 0.2 * diff(u, 3) - sin(3 * x) .* diff(u))
        N.rbc = 1
        V = null(N, pref)
        err[k, 4] = norm(N(V), 2)           # Check residual.
        @test err[k, 4] < 1e5 * tol
        @test size(V, 2) == 2
        err[k, 6] = mnorm(V' * V - eye(2), Inf)  # Check orthonomrality.
        @test err[k, 6] < tol
        err[k, 7] = norm(vec(feval(V, 1)), Inf)  # Check BC is satisfied.
        @test err[k, 7] < tol

        # Test system:
        L = chebop((x, u, v) -> [diff(u) + v; diff(v) + u])
        V = null(L, pref)
        err[k, 8] = norm(L * V, 2)  # Check residual.
        @test err[k, 8] < tol
        err[k, 9] = mnorm(V' * V - eye(2), Inf)  # Check orthonormality.
        @test err[k, 9] < tol

        # Test a more complicated system:
        L = chebop((x, u, v, w) -> [diff(u, 2) + diff(v) + w;
                                    2 * diff(v, 2) + diff(w);
                                    sin(x) .* u + diff(w, 2)])
        V = null(L, pref)
        err[k, 10] = norm(L * V, 2)  # Check residual.
        @test err[k, 8] < tol        # (sic: MATLAB checks err(k,8) here)
        err[k, 11] = mnorm(V' * V - eye(6), Inf)  # Check orthonormality.
        @test err[k, 9] < tol        # (sic: MATLAB checks err(k,9) here)

        # This comes from the Example ode-eig/Nullspace which was having some trouble.
        dom = [-pi, pi]
        L = chebop((x, u) -> diff(u, 2) + 0.1 * x .* (1 - x .^ 2) .* diff(u) + sin(x) .* u, dom)
        L.lbc = 0
        L.rbc = nothing
        v = null(L, pref)
        @test !isempty(v)

        # This comes from #1653
        L = chebop((r, u) -> (r - 0.7) .* diff(u, 2) - diff(u) - 3 * u, [1, 10])
        @test size(null(L, pref), 2) == 2

    end
end

# Port of tests/misc/test_ultrapoly.m
# (MATLAB U(x,:) is feval(U, x); MATLAB norm of a matrix (2-norm) is opnorm.)
using Chebfun, Test, LinearAlgebra
using Chebfun: linspace

@testset "misc/ultrapoly" begin
    pref = chebfunpref()

    tol = 1e-14

    # needs core: restrict (ultrapoly calls restrict(p, dom))
    @test_broken begin
        lambda = 2.1
        U = ultrapoly(10, lambda)
        r = roots(U)
        exact = jacpts(10, lambda - 0.5, lambda - 0.5)
        norm(sort(r) - sort(exact)) < tol
    end

    # needs core: restrict (ultrapoly calls restrict(p, dom))
    @test_broken begin
        lambda = 1.9
        U = ultrapoly(11, lambda)
        r = roots(U)
        exact = jacpts(11, lambda - 0.5, lambda - 0.5)
        norm(sort(r) - sort(exact)) < tol
    end

    # needs core: restrict (ultrapoly and jacpoly call restrict(p, dom))
    @test_broken begin
        lambda = 1.9
        U = ultrapoly(0:15, lambda)
        J = jacpoly(0:15, lambda - 0.5, lambda - 0.5)
        x = linspace(-1, 1, 100)
        UU = feval(U, x)
        JJ = feval(J, x)
        A = UU ./ JJ
        opnorm(A - ones(100, 1) * A[1:1, :]) < 1e4 * tol
    end

    # needs core: restrict (ultrapoly and jacpoly call restrict(p, dom))
    @test_broken begin
        lambda = 4
        U = ultrapoly(0:15, lambda)
        J = jacpoly(0:15, lambda - 0.5, lambda - 0.5)
        x = linspace(-1, 1, 100)
        UU = feval(U, x)
        JJ = feval(J, x)
        A = UU ./ JJ
        opnorm(A - ones(100, 1) * A[1:1, :]) < 1e5 * tol
    end

    # needs core: restrict (ultrapoly calls restrict(p, dom))
    @test_broken begin
        lambda = 0.25
        U = ultrapoly([0, 2, 3], lambda)
        C = chebcoeffs(U)
        tru = [1 0.0625 0
               0 0 0.078125
               0 0.3125 0
               0 0 0.234375]
        (size(C) == size(tru)) && (norm(vec(C) - vec(tru)) < tol)
    end
end

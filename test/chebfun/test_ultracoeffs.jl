# Port of tests/chebfun/test_ultracoeffs.m
using Chebfun, Test, LinearAlgebra, Random

@testset "chebfun/ultracoeffs" begin
    seedRNG(42)
    tol = 1e2 * eps()

    ##
    # needs core: restrict (in ultrapoly); arith: mtimes(::ChebFun, ::Vector)
    @test_broken begin
        n = 10
        lam = 0.1
        C = ultrapoly(0:n, lam)
        c = rand(n + 1)
        err = norm(c - vec(ultracoeffs(C * c, n + 1, lam)), Inf)
        err < tol
    end

    ##
    # needs arith: mtimes(::ChebFun, ::Vector)
    @test_broken begin
        n = 10
        L = legpoly(0:n)
        c = rand(n + 1)
        err = norm(c - vec(ultracoeffs(L * c, n + 1, 0.5)), Inf)
        err < tol
    end

    ##
    f = chebfun(exp)
    err = norm(vec(legcoeffs(f)) - vec(ultracoeffs(f, 0.5)), Inf)
    @test err < tol
    f = chebfun(exp)
    err = norm(vec(chebcoeffs(f, "kind", 2)) - vec(ultracoeffs(f, 1)), Inf)
    @test err < tol
end

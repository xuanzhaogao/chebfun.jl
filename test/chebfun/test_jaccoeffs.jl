# Port of tests/chebfun/test_jaccoeffs.m
using Chebfun, Test, LinearAlgebra, Random

@testset "chebfun/jaccoeffs" begin
    pref = chebfunpref()
    seedRNG(42)

    ## Smooth domain:
    # needs core: restrict (in jacpoly); arith: mtimes(::ChebFun, ::Vector)
    @test_broken begin
        n = 10
        a = 0.1
        b = -0.3
        J = jacpoly(0:n, a, b)
        c = rand(n + 1)
        f = J * c
        err = norm(c - vec(jaccoeffs(f, n + 1, a, b)), Inf)
        tol = 1e2 * eps()
        err < tol
    end

    ## Piecewise domain:
    # needs core: restrict (in jacpoly); arith: mtimes(::ChebFun, ::Vector); linalg: mldivide
    @test_broken begin
        n = 11
        a = 1.1
        b = -0.9
        J = jacpoly(0:n, a, b, [-1, 0, 1])
        c = rand(n + 1)
        f = J * c
        err = norm(c - vec(jaccoeffs(f, n + 1, a, b)), Inf)
        tol = 10 * vscale(f) * eps()
        err < tol
    end

    ## Check (.5, .5) and (-.5, -.5) special cases. (See #1589)
    f = chebfun(exp)
    err1 = norm(vec(jaccoeffs(f, -0.5, -0.5) - jaccoeffs(f, -0.5 + eps(), -0.5)), Inf)
    err2 = norm(vec(jaccoeffs(f, 0.5, 0.5) - jaccoeffs(f, 0.5 + eps(), 0.5)), Inf)
    @test err1 + err2 < 1e-12
end

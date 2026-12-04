using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_feval.m
@testset "chebfun2/feval" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> x)
    @test abs(f(pi / 6, pi / 12) - pi / 6) < tol
    f = chebfun2((x, y) -> x, [-1, 2, -pi / 2, pi])
    @test abs(f(0, 0)) < 1e-14
    @test abs(f(pi / 6, pi / 12) - pi / 6) < tol
    f = chebfun2((x, y) -> y, [-1, 2, -pi / 2, pi])
    @test abs(f(0, 0)) < 1e-14
    @test abs(f(pi / 6, pi / 12) - pi / 12) < tol
    # some harder tests.
    f = (x, y) -> cos(x) + sin(x * y)
    g = chebfun2(f)
    r = 0.126986816293506
    s = 0.632359246225410 # two fixed random number in domain.
    @test abs(f(r, s) - g(r, s)) < tol
    # Are we evaluating on arrays correctly
    seedRNG(0)
    r = rand(10)
    s = rand(10)
    rr, ss = meshgrid(r, s)
    @test norm(f.(r, s) - g(r, s)) < tol
    @test opnorm(f.(rr, ss) - g(rr, ss)) < tol  # on arrays as well.
    # Does this work off [-1,1]^2
    g = chebfun2(f, [-pi / 6, pi / 2, -pi / 12, sqrt(3)]) # strange domain.
    r = 0.126986816293506
    s = 0.632359246225410 # two fixed random number in domain.
    @test abs(f(r, s) - g(r, s)) < tol
    # Are we evaluating on arrays correctly
    r = rand(10)
    s = rand(10)
    rr, ss = meshgrid(r, s)
    @test norm(f.(r, s) - g(r, s)) < tol
    @test opnorm(f.(rr, ss) - g(rr, ss)) < 2 * tol # on arrays as well.
    # Evaluation at complex arguments.
    f = chebfun2((x, y) -> x + im * y)
    @test norm(f(-1, -1) - (-1 - im)) < tol
    @test norm(f(r, s) - (r + im * s)) < tol
    @test opnorm(f(rr, ss) - (rr + im * ss)) < tol # on arrays as well.
    # Evaluation at complex arguments, different syntax.
    f = chebfun2(z -> z)
    @test norm(f(-1 - im) - (-1 - im)) < tol
    @test norm(f(r + im * s) - (r + im * s)) < tol
    @test opnorm(feval(f, rr, ss) - (rr + im * ss)) < tol # on arrays as well.
    # Evaluation at transposed meshgrid
    op = (x, y) -> cos(pi * (x + y)) + y * sin(pi * x)
    yy, xx = meshgrid(linspace(-1, 1, 1001))
    f = chebfun2(op)
    @test opnorm(feval(f, xx, yy) - op.(xx, yy)) < 100 * tol
    # Check sizes:
    n = 10
    f = chebfun2((x, y) -> cos(x * y))
    x = ones(1, n)
    xx, yy = meshgrid(x)
    @test feval(f, 1, 1) isa Number
    @test size(feval(f, [1 1], [1 1])) == (1, 2)
    @test size(feval(f, [1; 1;;], [1; 1;;])) == (2, 1)
    @test size(feval(f, [1 1; 1 1], [1 1; 1 1])) == (2, 2)
    @test size(feval(f, x, x)) == size(x)
    @test size(feval(f, xx, yy)) == (n, n)
end

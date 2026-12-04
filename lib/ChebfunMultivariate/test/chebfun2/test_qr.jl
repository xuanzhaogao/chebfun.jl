using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_qr.m
@testset "chebfun2/qr" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    # Decomposition on [-1,1,-1,1]:
    x = chebpts(100)
    f = chebfun2((x, y) -> 1 / (10 + x^2 + y^2))
    Q, R, E = qr(f; nargout = 3)
    g = Q * R
    # Accurate decomposition:
    @test opnorm(fevalm(f, x, x) - fevalm(g, x, x)) < sqrt(tol)
    @test opnorm(Q' * Q - I) < tol
    @test opnorm(tril(R(:, E), -1)) < tol
    # Try the same thing on different domain:
    x = chebpts(100, [-2.1, 4.3])
    y = chebpts(100, [-1, 0.3])
    f = chebfun2((x, y) -> 1 / (10 + x^2 + y^2), [-2.1, 4.3, -1, 0.3])
    Q, R, E = qr(f; nargout = 3)
    g = Q * R
    # Accurate decomposition:
    @test opnorm(fevalm(f, x, y) - fevalm(g, x, y)) < sqrt(tol)
    @test opnorm(Q' * Q - I) < tol
    @test opnorm(tril(R(:, E), -1)) < tol
    # Different syntax for the same thing:
    Q1 = qr(f)
    Q2 = qr(f, 0)
    Q3, R3 = qr(f; nargout = 2)
    Q4, R4 = qr(f, 0; nargout = 2)
    Q5, R5, E1 = qr(f, "vector"; nargout = 3)
    Q6, R6, E2 = qr(f; nargout = 3)
    @test norm(Q1 - Q2) < tol
    @test norm(Q2 - Q3) < tol
    @test norm(Q3 - Q4) < tol
    @test norm(Q4 - Q5) < tol
    @test norm(Q5 - Q6) < tol
    @test norm(R3 - R4) < tol
    @test norm(R4 - R5) < tol
    @test norm(R5 - R6) < tol
    @test norm(E1 - E2) < tol
    ## Make sure strictly real functions have a strictly real QR:
    f = chebfun2((x, y) -> sin(exp(x * y)))
    Q, R = qr(f; nargout = 2)
    @test norm(imag(Q)) == 0
    @test norm(imag(R)) == 0
end

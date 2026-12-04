# Port of tests/spherefun/test_cdr.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/cdr" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = spherefun((lambda, theta) -> sin(theta) * sin(lambda))
    C, D, R = cdr(f; nargout = 3)
    @test norm(C - R) < tol
    f = spherefun((x, y, z) -> exp(-((x - 0.4)^2 + (y - 0.9)^2 + (z - 0.1)^2)))
    C, D, R = cdr(f; nargout = 3)
    @test norm(chebfun2((lam, th) -> feval(f, lam, th), [-pi, pi, -pi, pi]) - C * D * R') < tol
end

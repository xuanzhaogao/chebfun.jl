# Port of tests/spherefun/test_get.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefun/get" begin
    pref = chebfunpref()
    tol = 1e2 * pref.cheb2Prefs.chebfun2eps
    f = spherefun((x, y, z) -> 1 + sin(pi * x * y) + sin(pi * x * z))
    C, D, R = cdr(f; nargout = 3)
    @test norm([-pi, pi, 0, pi] - f.domain) < tol
    @test norm(C - f.cols) < tol
    @test norm(R - f.rows) < tol
    @test norm(1 ./ diag(D) - f.pivotValues) < tol
    @test all(size(f.pivotLocations) .== (length(f), 2))
    @test f.nonZeroPoles & (abs(f(0, 0, 1)) > tol)
end

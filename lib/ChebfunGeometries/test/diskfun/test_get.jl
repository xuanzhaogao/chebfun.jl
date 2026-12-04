# Port of tests/diskfun/test_get.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/get" begin
    pref = chebfunpref()
    tol = 1e2 * pref.cheb2Prefs.chebfun2eps
    f = diskfun((x, y) -> 1 + sin(pi * x * y) + sin(pi * x))
    C, D, R = cdr(f; nargout = 3)
    @test norm([-pi, pi, 0, 1] - f.domain) < tol
    @test norm(C - f.cols) < tol
    @test norm(R - f.rows) < tol
    @test norm(1 ./ diag(D) - f.pivotValues) < tol
    @test all(size(f.pivotLocations) .== (length(f), 2))
    @test f.nonZeroPoles & (abs(f(0, 0)) > tol)
end

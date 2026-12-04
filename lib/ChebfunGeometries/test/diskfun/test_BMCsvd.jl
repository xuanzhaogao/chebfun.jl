# Port of tests/diskfun/test_BMCsvd.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/BMCsvd" begin
    tol = 2e3 * chebfunpref().cheb2Prefs.chebfun2eps
    f = diskfun((x, y) -> sin(5 * pi * x * y) + sin(pi * x^2 * cos(2 * (y - 0.1))))
    s = BMCsvd(f)
    # Check resolved:
    @test s[end] < 1e3 * tol
    # Scale invariant:
    g = 100 * f
    t = BMCsvd(g)
    @test norm(s - t / 100) < tol
    # orthonormal cols
    u, s, v = BMCsvd(g; nargout = 3)
    @test abs(sum(u[:, 2] .* u[:, 27]) + sum(u[:, 12] .* u[:, 7]) + sum(v[:, 28] .* v[:, 21]) +
              sum(v[:, 1] .* v[:, 2]) + sum(u[:, 19] .* u[:, 19]) + sum(v[:, 1] .* v[:, 1]) - 2) < tol
end

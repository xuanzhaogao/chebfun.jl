# Port of tests/diskfun/test_cdr.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/cdr" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    # Check it works:
    f = diskfun((x, y) -> exp(-((x - 0.4)^2 + (y - 0.9)^2)))
    C, D, R = cdr(f; nargout = 3)
    @test norm(chebfun2((t, r) -> feval(f, t, r, "polar"), [-pi, pi, -1, 1]) - C * D * R') < tol
end

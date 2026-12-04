# Port of tests/diskfun/test_times.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/times" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    f = diskfun((x, y) -> sin(x * y))
    @test norm(f .* f - f .^ 2, Inf) < tol
    # Check for the case where f non-zero at the poles but g is zero at the
    # poles.  The flag should indicate that the poles are zero.
    z = diskfun((x, y) -> cos(x))
    f = diskfun((x, y) -> sin(y))
    g = z .* f
    @test g.nonZeroPoles == 0
    g = f .* z
    @test g.nonZeroPoles == 0
end

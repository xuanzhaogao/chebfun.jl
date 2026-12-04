# Port of tests/diskfunv/test_syntax.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfunv/syntax" begin
    pref = chebfunpref()
    tol = 1e5 * pref.cheb2Prefs.chebfun2eps
    for jj in 1:2
        f = (x, y) -> jj * sin(x * y)  # simple function.
        g = (x, y) -> jj * cos(x * y)
        fd = diskfun(f)
        gd = diskfun(g)
        F1 = diskfunv(f, g)
        F2 = diskfunv(fd, gd)
        F3 = [fd; gd]
        @test norm(F1 - F2) < tol
        @test norm(F2 - F3) < tol
    end
end

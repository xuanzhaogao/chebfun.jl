# Port of tests/spherefunv/test_syntax.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "spherefunv/syntax" begin
    # Check the spherefunv constructor for different syntax.
    pref = chebfunpref()
    tol = 1e5 * pref.cheb2Prefs.chebfun2eps

    for jj in 1:2
        f = (x, y, z) -> jj * sin(x * y * z)  # simple function.
        g = (lam, th) -> exp((cos(lam) * sin(th))^jj)
        h = (x, y, z) -> cos(jj * x) + f(x, y, z)
        fsphere = spherefun(f)
        gsphere = spherefun(g)
        hsphere = spherefun(h)
        F1 = spherefunv(f, g, h)
        F2 = spherefunv([f, g, h])
        F3 = spherefunv(fsphere, gsphere, hsphere)
        @test norm(F1 - F2) < tol
        @test norm(F2 - F3) < tol
    end
end

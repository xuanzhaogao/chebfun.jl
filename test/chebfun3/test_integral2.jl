# Port of tests/chebfun3/test_integral2.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun3/integral2" begin
    pref = chebfunpref()
    tol = 1e7 * pref.cheb3Prefs.chebfun3eps
    # needs chebfun2: chebfun2v constructor, diff, sum2 (surface integral)
    @test_broken begin
        S = chebfun2v((u, v) -> u * cos(v), (u, v) -> u * sin(v), (u, v) -> v, [0, 4, 0, 2pi])
        f = chebfun3((x, y, z) -> sqrt(1 + x^2 + y^2), [-4, 4, -4, 4, 0, 2pi])
        I = integral2(f, S)
        exact = 152pi / 3       # From https://www.youtube.com/watch?v=pAWLCFYsrVs
        abs(I - exact) < tol
    end
end

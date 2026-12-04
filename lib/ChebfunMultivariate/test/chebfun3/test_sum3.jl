# Port of tests/chebfun3/test_sum3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/sum3" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb3Prefs.chebfun3eps

    @test isempty(sum3(chebfun3()))

    f = chebfun3((x, y, z) -> 1)
    @test abs(sum3(f) - 8) < tol

    # f = cheb.gallery3('runge'), i.e., the 3D Runge function:
    f = chebfun3((x, y, z) -> 1 / (1 + x^2 + y^2 + z^2))
    @test abs(sum3(f) - 4.28685406230184188268) < tol

    f = chebfun3((x, y, z) -> x, [0, 1, 0, 2, 0, 3])
    @test abs(sum3(f) - 3) < tol
    f = chebfun3((x, y, z) -> y, [0, 1, 0, 2, 0, 3])
    @test abs(sum3(f) - 6) < tol
    f = chebfun3((x, y, z) -> z, [0, 1, 0, 2, 0, 3])
    @test abs(sum3(f) - 9) < tol
end

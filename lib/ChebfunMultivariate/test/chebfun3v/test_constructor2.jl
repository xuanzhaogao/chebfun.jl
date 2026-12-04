# Port of tests/chebfun3v/test_constructor2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/constructor2" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps

    # check the vectorize flag:
    # (MATLAB @(x,y,z) x.*y.*z vs the non-vectorised @(x,y,z) x*y*z; Julia
    # functions are pointwise, so both are the same function.)
    f1 = (x, y, z) -> x * y * z
    f2 = (x, y, z) -> x * y * z
    H1 = chebfun3v(f1, f1)
    H2 = chebfun3v(f2, f2, "vectorize")
    @test norm(H1 - H2) < tol

    f1 = (x, y, z) -> x * y * z
    f2 = (x, y, z) -> x * y * z
    dom = [-2, 3, -1, 0, -1, 1]
    H1 = chebfun3v(f1, f1, dom)
    H2 = chebfun3v(f2, f2, "vectorize", dom)
    @test norm(H1 - H2) < tol

    f1 = (x, y, z) -> x * y * z
    f2 = (x, y, z) -> x * y * z
    H1 = chebfun3v(f1, f1, f1)
    H2 = chebfun3v(f2, f2, f2, "vectorize")
    @test norm(H1 - H2) < tol

    f1 = (x, y, z) -> x * y * z
    f2 = (x, y, z) -> x * y * z
    H1 = chebfun3v(f1, f1, f1, dom)
    H2 = chebfun3v(f2, f2, f2, "vectorize", dom)
    @test norm(H1 - H2) < tol
end

# Port of tests/chebfun3/test_vectoriseFlag.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/vectoriseFlag" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb3Prefs.chebfun3eps
    dom = [-1, 1, -1, 1, -1, 1]
    f1 = chebfun3((x, y, z) -> x)
    f2 = chebfun3((x, y, z) -> x, "vectorize")
    f3 = chebfun3((x, y, z) -> x, dom, "vectorize")
    f4 = chebfun3((x, y, z) -> x, "vectorize", dom)
    @test norm(f1 - f2) < tol
    @test norm(f1 - f3) < tol
    @test norm(f1 - f4) < tol

    f1 = chebfun3((x, y, z) -> x * y * z)
    f2 = chebfun3((x, y, z) -> x * y * z, "vectorize")
    @test norm(f1 - f2) < tol
end

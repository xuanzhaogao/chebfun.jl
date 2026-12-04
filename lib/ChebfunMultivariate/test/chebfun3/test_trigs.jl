# Port of tests/chebfun3/test_trigs.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/trigs" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps
    fs = (cos, sin, tan, cosh, sinh, tanh, tand)
    g = chebfun3((x, y, z) -> x * y^2 * z^3)
    for fn in fs
        h = fn(g)
        exact = chebfun3((x, y, z) -> fn(x * y^2 * z^3))
        @test norm(h - exact) < tol
    end
end

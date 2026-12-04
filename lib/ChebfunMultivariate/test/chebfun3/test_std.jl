# Port of tests/chebfun3/test_std.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/std" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb3Prefs.chebfun3eps
    f1 = chebfun3((x, y, z) -> x^2 + y * z) # f1 has x-std equal to sqrt(4/45).
    f2 = chebfun3((x, y, z) -> y^2 + x * z) # f2 has y-std equal to sqrt(4/45).
    f3 = chebfun3((x, y, z) -> z^2 + x * y) # f3 has z-std equal to sqrt(4/45).
    @test begin
        exact = chebfun2((x, y) -> sqrt(4 / 45)) # x-std of y.*z equals 0.
        h1 = std(f1)
        h2 = std(f1, [], 1)
        h3 = std(f2, [], 2)
        h4 = std(f3, [], 3)
        norm(h1 - exact) < tol && norm(h2 - exact) < tol && norm(h3 - exact) < tol &&
            norm(h4 - exact) < tol
    end
end

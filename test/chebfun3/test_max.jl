# Port of tests/chebfun3/test_max.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun3/max" begin
    pref = chebfunpref()
    tol = 1e11 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> cos(x * y * z))
    # needs chebfun2: chebfun2 constructor from values and simplify
    @test_broken begin
        g = chebfun2((x, y) -> 1 + 0 * x)
        norm(max(f) - g) < tol && norm(max(f, []) - g) < tol &&
            norm(max(f, [], 2) - g) < tol && norm(max(f, [], 3) - g) < tol
    end
    h5 = max(f, [], 4)
    @test norm(h5 - f) < tol
end

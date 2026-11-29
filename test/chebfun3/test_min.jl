# Port of tests/chebfun3/test_min.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun3/min" begin
    pref = chebfunpref()
    tol = 1e11 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> x^2 + y^2 + z^2)
    # needs chebfun2: chebfun2 constructor from values and simplify
    @test_broken begin
        exactMin = chebfun2((y, z) -> y^2 + z^2)
        norm(min(f) - exactMin) < tol && norm(min(f, []) - exactMin) < tol &&
            norm(min(f, [], 2) - exactMin) < tol && norm(min(f, [], 3) - exactMin) < tol
    end
    h = min(f, [], 4) # Should be f itself.
    @test norm(h - f) < tol
end

# Port of tests/chebfun3/test_min3.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/min3" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb3Prefs.chebfun3eps
    a = 0.3
    b = -0.4322
    c = -0.83343
    f = chebfun3((x, y, z) -> (x - a)^2 + (y - b)^2 + (z - c)^2)
    exactVal = 0
    val, _ = min3(f; nargout = 2)
    @test abs(val - exactVal) < tol
end

# Port of tests/chebfun3v/test_curl.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/curl" begin
    pref = chebfunpref()
    tol = 50 * pref.cheb3Prefs.chebfun3eps

    # Check definition:
    F = chebfun3v((x, y, z) -> cos(x), (x, y, z) -> sin(y), (x, y, z) -> x * y)
    curlF = [diff(F(3), 1, 2) - diff(F(2), 1, 3);
             diff(F(1), 1, 3) - diff(F(3), 1, 1);
             diff(F(2), 1, 1) - diff(F(1), 1, 2)]
    @test norm(curlF - curl(F)) < tol

    # Curl of a gradient vector field is zero:
    f = chebfun3((x, y, z) -> cos(x + y^2) + sin(y) + y)
    F = gradient(f)
    @test norm(curl(F)) < tol
end

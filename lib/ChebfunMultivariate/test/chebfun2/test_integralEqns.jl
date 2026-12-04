using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_integralEqns.m
@testset "chebfun2/integralEqns" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    # Fred on [-1 1 -1 1]
    F = chebfun2((x, y) -> cos(x) + sin(y))
    v = chebfun(x -> cos(x))
    g = fred(F, v)
    exact = chebfun(x -> 2 * sin(1) * cos(x))'
    @test norm(g - exact) < tol
    g = fred(F', v)
    exact = chebfun(x -> 2 * sin(1) * sin(x) + 1 + sin(1) * cos(1))'
    @test norm(g - exact) < tol
    # Fred on [-3 4 -2 0]
    F = chebfun2((x, y) -> cos(x) + sin(y), [-3, 4, -2, 0])
    v = chebfun(x -> cos(x), [-2, 0])
    g = fred(F, v)
    exact = chebfun(x -> sin(2) * cos(x) - sin(2)^2 / 2, [-3, 4])'
    @test norm(g - exact) < tol
    v = chebfun(x -> cos(x), [-3, 4])
    g = fred(F', v)
    exact = chebfun(x -> (sin(3) + sin(4)) * sin(x) + 0.25 * (14 + sin(6) + sin(8)), [-2, 0])'
    @test norm(g - exact) < tol
    # Volt on [-1 1 -1 1]
    F = chebfun2((x, y) -> cos(x) + sin(y))
    v = chebfun(x -> cos(x))
    g = volt(F, v)
    exact = chebfun(x -> 0.25 * (cos(2) - cos(2 * x)) + (sin(x) + sin(1)) * cos(x))'
    @test norm(g - exact) < tol
    g = volt(F', v)
    exact = chebfun(x -> sin(x) * (sin(x) + sin(1)) + 0.25 * (2 * x + sin(2 * x) + 2 + sin(2)))'
    @test norm(g - exact) < tol
    # Test fred construction with the deprecated style.
    # (FRED(K, DOMAIN) is the @domain/fred.m operator constructor.)
    K = (s, t) -> exp(-abs(s - t))
    F = fred(K, domain([-1, 1]))
    @test all(F.domain .== [-1, 1])
end

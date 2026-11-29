using Chebfun, Test, LinearAlgebra, Random
using Chebfun: linspace, _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_integral.m
using SpecialFunctions: besselj
@testset "chebfun2/integral" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    # circle
    c = chebfun(t -> exp(im * t), [0, 2 * pi])
    f = chebfun2((x, y) -> 1 + 0 * x)
    @test abs(integral(f, c) - 2 * pi) < tol
    f = chebfun2((x, y) -> cos(x))
    @test abs(integral(f, c) - 2 * pi * besselj(0, 1)) < tol
    f = chebfun2((x, y) -> cos(x * y))
    exact = sum(chebfun(t -> cos(cos(t) * sin(t)), [0, 2 * pi]))
    @test abs(integral(f, c) - exact) < tol
    # Test integral along a real curve:
    f = chebfun2((x, y) -> cos(x) + sin(y))
    c = chebfun(t -> t)
    exact = sum(chebfun(t -> cos(t)))
    @test abs(integral(f, c) - exact) < tol
end

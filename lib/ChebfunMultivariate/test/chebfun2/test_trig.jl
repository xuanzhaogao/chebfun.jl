using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_trig.m
@testset "chebfun2/trig" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    f = [cos, sin, tan, cosh, sinh, tanh, tand]
    g = chebfun2((x, y) -> x * y^2)
    for jj in 1:7
        fj = f[jj]
        h = fj(g)
        exact = chebfun2((x, y) -> fj(x * y^2))
        @test norm(h - exact) < tol
    end
    # Make a rank-1 'trig' chebfun2 from coeffs:
    u = rand(10)
    v = rand(10)
    u = chebfun(u, "trig")
    v = chebfun(v, "trig")
    exact = u * transpose(v)
    coeffs = trigcoeffs(u) * transpose(trigcoeffs(v))
    f = chebfun2(coeffs, "coeffs", "trig")
    @test norm(f - exact) < tol
    # Try a few explicit ones
    C0 = zeros(3, 3)
    C = copy(C0)
    C[2, 2] = 1
    f = chebfun2(C, "trig", "coeffs")
    @test norm(f - 1) < tol
    x = chebfun2((x, y) -> x)
    y = chebfun2((x, y) -> y)
    C = copy(C0)
    C[1, 2] = 1
    f = chebfun2(C, "trig", "coeffs")
    @test norm(f - exp(-im * pi * y)) < tol
    C = copy(C0)
    C[2, 1] = 0.5
    C[2, 3] = 0.5
    f = chebfun2(C, "trig", "coeffs")
    @test norm(f - cos(pi * x)) < tol
    f = chebfun2((x, y) -> sin(2 * pi * x), "trig")
    g = chebfun2((x, y) -> cos(2 * pi * x) + 2, "trig")
    @test isPeriodicTech(f + 1)
    @test isPeriodicTech(f .^ 2)
    @test isPeriodicTech(f ./ g)
end

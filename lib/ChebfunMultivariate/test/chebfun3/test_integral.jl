# Port of tests/chebfun3/test_integral.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/integral" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3((x, y, z) -> 2x * y + 3z)
    curve = chebfun(t -> [2t, 5t, 4t], [0, 1])
    exact = 38 * sqrt(5)
    @test abs(integral(f, curve) - exact) / exact < tol

    f = chebfun3((x, y, z) -> x^2 * z)
    curve = chebfun(t -> [-t, 6 + 2t, 2 + 5t], [0, 1])
    exact = 23 * sqrt(30) / 12
    @test abs(integral(f, curve) - exact) / exact < tol

    dom = [-1, 1, -1, 1, 0, 12pi]
    f = chebfun3((x, y, z) -> x * y * z, dom)
    curve = chebfun(t -> [cos(t), sin(t), 3t], [0, 4pi])
    exact = -3 * sqrt(10) * pi
    @test abs(integral(f, curve) - exact) / exact < tol
end

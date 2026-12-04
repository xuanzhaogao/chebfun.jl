# Port of tests/diskfun/test_integral.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test
@testset "diskfun/integral" begin
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps
    # test empty diskfun
    f = diskfun()
    @test integral(f) == 0
    @test integral(f, chebfun(x -> x)) == 0
    # test unitcircle feature
    f = diskfun((x, y) -> sin(x^2 + 3 * y))
    @test abs(sum(f(:, 1)) - integral(f, "unitcircle")) < tol
    @test abs(integral(diskfun_harmonic(3, 2, "neumann"), "unitcircle")) < tol
    # test integral along a contour (need more rigorous tests when
    # complex-valued diskfuns are supported)
    z = chebfun(x -> 0.5 * exp(1im * pi * x))
    g = diskfun((x, y) -> exp(-2 * x^2 - 2 * y^2))
    @test abs(0.5 * sum(g(:, 0.5)) - integral(g, z)) < tol
    z = chebfun(x -> x * exp(1im * pi / 4))
    @test abs(sum(g(pi / 4, :)) - integral(g, z)) < tol
end

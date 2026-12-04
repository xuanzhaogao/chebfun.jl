using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_gradys_function2.m
@testset "chebfun2/gradys_function2" begin
    pref = chebfunpref()
    tol = 1e2 * pref.cheb2Prefs.chebfun2eps
    # Another variant on Grady's function:
    g = (x, y) -> exp(-((x - 0.2)^2 + (y - 0.33)^2) / max(1 - ((x - 0.2)^2 + (y - 0.33)^2), 0))
    f = chebfun2(g, [-pi, pi, -pi, pi])
    xx, yy = meshgrid(linspace(-pi, pi, 101))
    err = g.(xx, yy) - f(xx, yy)
    @test norm(vec(err), Inf) < 2e3 * tol
end

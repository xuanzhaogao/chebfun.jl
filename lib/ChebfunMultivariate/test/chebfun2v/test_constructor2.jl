# Port of tests/chebfun2v/test_constructor2.m
# Test the Chebfun2v constructor when performing simple arithmetic
# operations.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/constructor2" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps

    # check the vectorize flag:
    # (MATLAB: f1 = @(x,y) x.*y; f2 = @(x,y) x*y, the latter not vectorised.)
    f1 = (x, y) -> x .* y
    f2 = (x, y) -> x * y
    H1 = chebfun2v(f1, f1)
    H2 = chebfun2v(f2, f2, "vectorize")
    @test norm(H1 - H2) < tol

    H1 = chebfun2v(f1, f1, [-2, 3, -1, 0])
    H2 = chebfun2v(f2, f2, "vectorize", [-2, 3, -1, 0])
    @test norm(H1 - H2) < tol

    H1 = chebfun2v(f1, f1, f1)
    H2 = chebfun2v(f2, f2, f2, "vectorize")
    @test norm(H1 - H2) < tol

    H1 = chebfun2v(f1, f1, f1, [-2, 3, -1, 0])
    H2 = chebfun2v(f2, f2, f2, "vectorize", [-2, 3, -1, 0])
    @test norm(H1 - H2) < tol

    # Test the constructor with a surface example:
    u = chebfun2((u, v) -> u, [0, 2 * pi, -1, 1])
    v = chebfun2((u, v) -> v, [0, 2 * pi, -1, 1])
    x = (1 + 0.5 * v .* cos(u / 2)) .* cos(u)
    y = (1 + 0.5 * v .* cos(u / 2)) .* sin(u)
    z = 0.5 * v .* sin(u / 2)
    r = [x; y; z]
    ru = diff(r, 1, 1)
    rv = diff(r, 1, 2)
    @test norm(ru' * rv, Inf) < 10 * tol

    V = [sin(5 * u); cos(5 * v); 0]
    @test V isa ChebFun2v && V.nComponents == 3
end

# Port of tests/chebfun2v/test_threecomponents.m
# A chebfun2v test for checking that chebfun2v objects with three
# components is working correctly.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/threecomponents" begin
    pref = chebfunpref()
    tol = 1e5 * pref.cheb2Prefs.chebfun2eps

    # Different calls to the constructor.
    f = chebfun2((x, y) -> x)
    F1 = chebfun2v(f, f, f)    # from chebfun2 objects.
    F2 = chebfun2v((x, y) -> x, (x, y) -> x, (x, y) -> x)   # handles.
    @test norm(F1 - F2) < tol

    # With domains.
    d = [-1, 1, -1, 1]
    f = chebfun2((x, y) -> x, d)
    F1 = chebfun2v(f, f, f, d)    # from chebfun2 objects.
    F2 = chebfun2v((x, y) -> x, (x, y) -> x, (x, y) -> x, d)   # handles.
    @test norm(F1 - F2) < tol

    # Plus chebfun2v objects.
    G = chebfun2v(f, 2 * f, 3 * f)
    H = F1 + G
    @test norm(H(1, 1) - [2, 3, 4]) < tol
    H = G + 1
    @test norm(H(pi / 6, 1) - pi / 6 * [1, 2, 3] .- 1) < tol
    H = G + [1 2 3]
    @test norm(H(pi / 6, 1) - pi / 6 * [1, 2, 3] - [1, 2, 3]) < tol

    # in reverse
    H = 1 + G
    @test norm(H(pi / 6, 1) - pi / 6 * [1, 2, 3] .- 1) < tol
    H = [1 2 3] + G
    @test norm(H(pi / 6, 1) - pi / 6 * [1, 2, 3] - [1, 2, 3]) < tol

    # .* chebfun2v objects.
    G = chebfun2v(f, 2 * f, 3 * f)
    H = G .* 1
    @test norm(H(pi / 6, 1) - G(pi / 6, 1)) < tol
    H = G .* [1, 2, 3]
    @test norm(H(pi / 6, 1) - pi / 6 * [1, 4, 9]) < tol

    # in reverse
    H = 1 .* G
    @test norm(H(pi / 6, 1) - G(pi / 6, 1)) < tol
    H = [1, 2, 3] .* G
    @test norm(H(pi / 6, 1) - pi / 6 * [1, 4, 9]) < tol

    # * chebfun2v objects.
    G = chebfun2v(f, 2 * f, 3 * f)
    H = G * 1
    @test norm(H(pi / 6, 1) - G(pi / 6, 1)) < tol
    H = G' * [1, 2, 3]   # inner product
    @test norm(H - (f + 4 * f + 9 * f)) < tol

    # in reverse
    H = 1 * G
    @test norm(H(pi / 6, 1) - G(pi / 6, 1)) < tol
    @test_throws Exception [1, 2, 3] * G   # this should fail.

    # Vector calculus identities
    f = chebfun2((x, y) -> sin(x * y))

    @test norm(curl(F1 + G) - (curl(F1) + curl(G))) < 100 * tol
    @test norm(divergence(f * G) - (dot(G, [grad(f); 0]) + f .* divergence(G))) < 100 * tol
    @test norm(divergence(curl(G))) < 10 * tol
    @test norm(divergence(grad(f)) - laplacian(f)) < 10 * tol
    @test norm(curl(curl(G)) - ([grad(divergence(G)); 0] - laplacian(G))) < 10 * tol

    # Torus example:
    u = chebfun2((u, v) -> u, [0, 2 * pi, 0, 2 * pi])
    v = chebfun2((u, v) -> v, [0, 2 * pi, 0, 2 * pi])
    x = (3 + cos(v)) .* cos(u)
    y = (3 + cos(v)) .* sin(u)
    z = sin(v)
    r = [x; y; z]
    n = normal(r)
    f = x
    r1 = diff(r, 1, 1)
    r2 = diff(r, 1, 2)
    g = diff(f, 1, 1) * r1 + diff(f, 1, 2) * r2
    V = cross(n, g)

    # Test diff:
    f1 = diff(V(2), 1, 2)
    f2 = diff(r, 1, 2)
    f = f1 * f2
    fc = f.components
    fx = fc[1]

    # should be zero on the boundary.
    @test norm(fx(2 * pi, :)) < 10 * tol
    @test norm(fx(0, :)) < 10 * tol
end

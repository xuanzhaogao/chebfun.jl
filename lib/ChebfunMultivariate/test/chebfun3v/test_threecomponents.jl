# Port of tests/chebfun3v/test_threecomponents.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/threecomponents" begin
    # Testing chebfun3v objects with three components.
    pref = chebfunpref()
    tol = 1e5 * pref.cheb3Prefs.chebfun3eps

    # Different calls to the constructor.
    f = chebfun3((x, y, z) -> x)
    F1 = chebfun3v(f, f, f) # from chebfun3 objects.
    F2 = chebfun3v((x, y, z) -> x, (x, y, z) -> x, (x, y, z) -> x) # handles.
    @test norm(F1 - F2) < tol

    # With domains.
    dom = [-1, 1, -1, 1, -1, 1]
    f = chebfun3((x, y, z) -> x, dom)
    F1 = chebfun3v(f, f, f, dom) # from chebfun3 objects.
    F2 = chebfun3v((x, y, z) -> x, (x, y, z) -> x, (x, y, z) -> x, dom) # handles.
    @test norm(F1 - F2) < tol

    # Plus chebfun3v objects:
    G = chebfun3v(f, 2 * f, 3 * f)
    H = F1 + G
    @test norm(H(1, 1, 1) - [2, 3, 4]) < tol

    H = G + 1
    @test norm(H(pi / 6, 0.5, pi / 2) - pi / 6 * [1, 2, 3] .- 1) < tol

    H = G + [1 2 3]
    @test norm(H(pi / 6, 0.5, pi / 2) - pi / 6 * [1, 2, 3] - [1, 2, 3]) < tol

    # in reverse
    H = 1 + G
    @test norm(H(pi / 6, 0.5, pi / 2) - pi / 6 * [1, 2, 3] .- 1) < tol

    H = [1 2 3] + G
    @test norm(H(pi / 6, 0.5, pi / 2) - pi / 6 * [1, 2, 3] - [1, 2, 3]) < tol

    # .* chebfun3v objects.
    G = chebfun3v(f, 2 * f, 3 * f)
    H = G .* 1
    @test norm(H(pi / 6, 0.5, pi / 2) - G(pi / 6, 0.5, pi / 2)) < tol

    H = G .* [1 2 3]'
    @test norm(H(pi / 6, 0.5, pi / 2) - pi / 6 * [1, 4, 9]) < tol

    # in reverse
    H = 1 .* G
    @test norm(H(pi / 6, 0.5, pi / 2) - G(pi / 6, 0.5, pi / 2)) < tol

    H = [1 2 3]' .* G
    @test norm(H(pi / 6, 0.5, pi / 2) - pi / 6 * [1, 4, 9]) < tol

    # * chebfun3v objects.
    G = chebfun3v(f, 2 * f, 3 * f)
    H = G * 1
    @test norm(H(pi / 6, 0.5, pi / 2) - G(pi / 6, 0.5, pi / 2)) < tol

    H = G' * [1 2 3]'   # inner product
    @test norm(H - (f + 4 * f + 9 * f)) < tol

    # in reverse
    H = 1 * G
    @test norm(H(pi / 6, 0.5, pi / 2) - G(pi / 6, 0.5, pi / 2)) < tol
    @test_throws Exception [1 2 3]' * G  # this should fail .

    # Vector calculus identities
    f = chebfun3((x, y, z) -> sin(x * y * z))

    @test norm(curl(F1 + G) - (curl(F1) + curl(G))) < 100 * tol

    @test norm(divergence(f * G) - (dot(G, grad(f)) + f .* divergence(G))) < 100 * tol

    @test norm(divergence(curl(G))) < 10 * tol

    @test norm(divergence(grad(f)) - laplacian(f)) < 10 * tol

    @test norm(curl(curl(G)) - (grad(divergence(G)) - laplacian(G))) < 10 * tol
end

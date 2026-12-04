# Port of tests/chebfun2v/test_twocomponents.m
# A chebfun2v test for checking that chebfun2v objects with two
# components is working correctly.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random

@testset "chebfun2v/twocomponents" begin
    pref = chebfunpref()
    tol = 1e5 * pref.cheb2Prefs.chebfun2eps

    # Different calls to the constructor.
    f = chebfun2((x, y) -> x)
    F1 = chebfun2v(f, f)   # from chebfun2 objects.
    F2 = chebfun2v((x, y) -> x, (x, y) -> x)   # handles.
    @test norm(F1 - F2) < tol

    # With domains.
    d = [-1, 1, -1, 1]
    f = chebfun2((x, y) -> x, d)
    F1 = chebfun2v(f, f, d)   # from chebfun2 objects.
    F2 = chebfun2v((x, y) -> x, (x, y) -> x, d)   # handles.
    @test norm(F1 - F2) < tol

    # Plus chebfun2v objects.
    G = chebfun2v(f, 2 * f)
    H = F1 + G
    @test norm(H(1, 1) - [2, 3]) < tol
    H = G + 1
    @test norm(H(pi / 6, 1) - pi / 6 * [1, 2] .- 1) < tol
    H = G + [1 2]
    @test norm(H(pi / 6, 1) - pi / 6 * [1, 2] - [1, 2]) < tol

    # in reverse
    H = 1 + G
    @test norm(H(pi / 6, 1) - pi / 6 * [1, 2] .- 1) < tol
    H = [1 2] + G
    @test norm(H(pi / 6, 1) - pi / 6 * [1, 2] - [1, 2]) < tol

    # .* chebfun2v objects.
    G = chebfun2v(f, 2 * f)
    H = G .* 1
    @test norm(H(pi / 6, 1) - G(pi / 6, 1)) < tol
    H = G .* [1, 2]
    @test norm(H(pi / 6, 1) - pi / 6 * [1, 4]) < tol

    # in reverse
    H = 1 .* G
    @test norm(H(pi / 6, 1) - G(pi / 6, 1)) < tol
    H = [1, 2] .* G
    @test norm(H(pi / 6, 1) - pi / 6 * [1, 4]) < tol

    # * chebfun2v objects.
    G = chebfun2v(f, 2 * f)
    H = G * 1
    @test norm(H(pi / 6, 1) - G(pi / 6, 1)) < tol
    H = G' * [1, 2]   # inner product
    @test norm(H - (f + 4 * f)) < tol

    # in reverse
    H = 1 * G
    @test norm(H(pi / 6, 1) - G(pi / 6, 1)) < tol
    @test_throws Exception [1, 2] * G   # this should fail.

    # Vector calculus identities
    f = chebfun2((x, y) -> sin(x * y))

    @test norm(curl(F1 + G) - (curl(F1) + curl(G))) < 100 * tol
    @test norm(divergence(f * G) - (dot(G, grad(f)) + f .* divergence(G))) < 100 * tol
    @test norm(diff(curl(G), 1, 1) + diff(curl(G), 1, 2)) < 10 * tol
    @test norm(divergence(grad(f)) - laplacian(f)) < 10 * tol
end

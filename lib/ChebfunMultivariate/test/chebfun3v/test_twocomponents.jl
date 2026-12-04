# Port of tests/chebfun3v/test_twocomponents.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3v/twocomponents" begin
    # Testing chebfun3v objects with two components.
    pref = chebfunpref()
    tol = 1e5 * pref.cheb3Prefs.chebfun3eps

    # Different calls to the constructor.
    f = chebfun3((x, y, z) -> x)
    F1 = chebfun3v(f, f) # from chebfun3 objects.
    F2 = chebfun3v((x, y, z) -> x, (x, y, z) -> x) # from handles.
    @test norm(F1 - F2) < tol

    # With domains.
    dom = [-1, 1, -1, 1, -1, 1]
    f = chebfun3((x, y, z) -> x, dom)
    F1 = chebfun3v(f, f, dom) # from chebfun3 objects.
    F2 = chebfun3v((x, y, z) -> x, (x, y, z) -> x, dom) # from handles.
    @test norm(F1 - F2) < tol

    # Plus chebfun3v objects.
    G = chebfun3v(f, 2 * f)
    H = F1 + G
    @test norm(H(1, 1, 1) - [2, 3]) < tol

    H = G + 1
    @test norm(H(pi / 6, 1, 1) - pi / 6 * [1, 2] .- 1) < tol

    H = G + [1 2]
    @test norm(H(pi / 6, 1, 1) - pi / 6 * [1, 2] - [1, 2]) < tol

    # in reverse
    H = 1 + G
    @test norm(H(pi / 6, 1, 1) - pi / 6 * [1, 2] .- 1) < tol

    H = [1 2] + G
    @test norm(H(pi / 6, 1, 1) - pi / 6 * [1, 2] - [1, 2]) < tol

    # .* chebfun3v objects.
    G = chebfun3v(f, 2 * f)
    H = G .* 1
    @test norm(H(pi / 6, 1, 1) - G(pi / 6, 1, 1)) < tol

    H = G .* [1 2]'
    @test norm(H(pi / 6, 1, 1) - pi / 6 * [1, 4]) < tol

    # in reverse
    H = 1 .* G
    @test norm(H(pi / 6, 1, 1) - G(pi / 6, 1, 1)) < tol

    H = [1 2]' .* G
    @test norm(H(pi / 6, 1, 1) - pi / 6 * [1, 4]) < tol

    # * chebfun3v objects.
    G = chebfun3v(f, 2 * f)
    H = G * 1
    @test norm(H(pi / 6, 1, 1) - G(pi / 6, 1, 1)) < tol

    H = G' * [1 2]'   # inner product
    @test norm(H - (f + 4 * f)) < tol

    # in reverse
    H = 1 * G
    @test norm(H(pi / 6, 1, 1) - G(pi / 6, 1, 1)) < tol

    @test_throws Exception [1 2]' * G  # this should fail .
end

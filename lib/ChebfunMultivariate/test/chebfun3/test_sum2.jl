# Port of tests/chebfun3/test_sum2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/sum2" begin
    pref = chebfunpref()
    tol = 1e5 * pref.cheb3Prefs.chebfun3eps

    ff = "x.^2 + 4*y - 5*z"
    dom = [11, 14, 7, 10, 5, 9]
    f = chebfun3(ff, dom)

    exact12 = chebfun(z -> 1719 - 45z, dom[5:6])
    @test norm(sum2(f) - exact12) < tol
    @test norm(sum2(f, [1, 2]) - exact12) < tol
    @test norm(sum2(f, [2, 1]) - exact12) < tol

    exact23 = chebfun(x -> 12x^2 - 12, dom[1:2])
    @test norm(sum2(f, [2, 3]) - exact23) < tol
    @test norm(sum2(f, [3, 2]) - exact23) < tol

    exact13 = chebfun(y -> 48y + 1464, dom[3:4])
    @test norm(sum2(f, [1, 3]) - exact13) < tol
    @test norm(sum2(f, [3, 1]) - exact13) < tol

    # Complex-valued:
    f = chebfun3((x, y, z) -> 1im * x^2 + 2im * y^2 + z^2)
    exactZ = chebfun(z -> 4z^2 + 4im)
    @test norm(sum2(f) - exactZ) < tol
    exactY = chebfun(y -> 8im * y^2 + 4 / 3 * (1 + 1im))
    @test norm(sum2(f, [1, 3]) - exactY) < tol
    exactX = chebfun(x -> 1im * (4x^2 + 8 / 3) + 4 / 3)
    @test norm(sum2(f, [2, 3]) - exactX) < tol
end

# Port of tests/chebfun3/test_squeeze.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun3/squeeze" begin
    pref = chebfunpref()
    tol = 10 * pref.cheb3Prefs.chebfun3eps

    f = chebfun3((x, y, z) -> cos(x * y * z))
    g = squeeze(f)
    @test norm(f - g) < tol

    f = squeeze(chebfun3((x, y, z) -> cos(x)))
    g = chebfun(x -> cos(x))
    @test norm(f - g) < tol

    f = squeeze(chebfun3((x, y, z) -> cos(y), [-1, 1, -2, 3, -1, 1]))
    g = chebfun(x -> cos(x), [-2, 3])
    @test norm(f - g) < tol

    f = squeeze(chebfun3((x, y, z) -> sin(z), [-1, 1, -2, 3, -pi, pi]))
    g = chebfun(x -> sin(x), [-pi, pi])
    @test norm(f - g) < tol

    # needs chebfun2: chebfun2 constructor and outer products
    @test_broken begin
        f = squeeze(chebfun3((x, y, z) -> cos(y * z)))
        g = chebfun2((x, y) -> cos(x * y))
        norm(f - g) < tol
    end
    @test_broken begin
        f = squeeze(chebfun3((x, y, z) -> cos(x * z)))
        g = chebfun2((x, y) -> cos(x * y))
        norm(f - g) < tol
    end
    @test_broken begin
        f = squeeze(chebfun3((x, y, z) -> cos(x * y)))
        g = chebfun2((x, y) -> cos(x * y))
        norm(f - g) < tol
    end
end

# Port of tests/spherefun/test_inherited.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: mexp, mlog, mcosh, msinh, mtan, mtanh, msqrt, fliplr, flipud, uplus
using ChebfunMultivariate: flipdim
@testset "spherefun/inherited" begin
    # Test the methods that SPHEREFUN inherits from SEPARABLEAPPROX.
    tol = 1e2 * chebfunpref().cheb2Prefs.chebfun2eps

    # abs
    f = spherefun((x, y, z) -> -1 + 0 * x)
    h = spherefun((x, y, z) -> 1 + 0 * x)
    g = abs(f)
    @test norm(g - h) < tol

    # cos
    f = spherefun((x, y, z) -> cos(x))
    h = spherefun((x, y, z) -> cos(cos(x)))
    g = cos(f)
    @test norm(g - h) < tol

    # cosh
    f = spherefun((x, y, z) -> cos(x))
    h = spherefun((x, y, z) -> mcosh(cos(x)))
    g = cosh(f)
    @test norm(g - h) < tol

    # conj
    f = spherefun((x, y, z) -> x)
    g = conj(f)
    @test norm(f - g) < tol

    # ctranspose
    f = spherefun((x, y, z) -> y)
    g = f'
    @test norm(f - g) < tol

    # diag
    f = spherefun((lam, theta) -> sin(theta) * cos(lam))
    h = chebfun(x -> sin(x) * cos(x), [0, pi])
    g = diag(f)
    @test norm(g - h) < tol

    # exp
    f = spherefun((x, y, z) -> cos(x) + sin(y))
    h = spherefun((x, y, z) -> mexp(cos(x) + sin(y)))
    g = exp(f)
    @test norm(g - h) < tol

    # flips
    f = spherefun((lam, theta) -> sin(theta) * cos(lam))
    g1 = spherefun((lam, theta) -> sin(theta) * cos(-lam))
    g2 = spherefun((lam, theta) -> sin(-theta) * cos(lam))
    h1 = fliplr(f)
    h2 = flipud(f)
    h3 = flipdim(f, 1)
    h4 = flipdim(f, 2)
    @test norm(g1 - h1) < tol
    @test norm(g2 - h2) < tol
    @test norm(g2 - h3) + norm(g1 - h4) < tol

    # imag
    f = spherefun((x, y, z) -> x)
    g = imag(f)
    @test norm(g) < tol

    # isequal
    f = spherefun((x, y, z) -> cos(x))
    g = spherefun((x, y, z) -> cos(-x))
    @test isequal(f, g)
    f = spherefun((x, y, z) -> cos(x))
    g = spherefun((x, y, z) -> cos(x) + 1)
    @test !isequal(f, g)

    # isreal
    f = spherefun((x, y, z) -> x)
    @test isreal(f)
    f = spherefun((x, y, z) -> cos(x * y * z))
    @test isreal(f)

    # iszero
    f = spherefun((x, y, z) -> 0 * cos(x * y * z))
    @test iszero(f)
    f = spherefun(zeros(10, 10))
    @test iszero(f)

    # length
    f = spherefun((x, y, z) -> cos(z))
    m, n = length(f; nargout = 2)
    @test m == 1

    # log
    f = spherefun((x, y, z) -> mexp(z))
    h = spherefun((x, y, z) -> z)
    g = log(f)
    @test norm(g - h) < tol

    # sin
    f = spherefun((x, y, z) -> cos(x * y))
    h = spherefun((x, y, z) -> sin(cos(x * y)))
    g = sin(f)
    @test norm(g - h) < tol

    # sinh
    f = spherefun((x, y, z) -> cos(x * y))
    h = spherefun((x, y, z) -> msinh(cos(x * y)))
    g = sinh(f)
    @test norm(g - h) < tol

    # size
    @test size(f, 1) == Inf && size(f, 2) == Inf

    # sqrt
    f = spherefun((x, y, z) -> cos(x * y)^2)
    h = spherefun((x, y, z) -> cos(x * y))
    g = sqrt(f)
    @test norm(g - h) < tol

    # tan
    f = spherefun((x, y, z) -> cos(x * y))
    h = spherefun((x, y, z) -> mtan(cos(x * y)))
    g = tan(f)
    @test norm(g - h) < 10 * tol

    # tand
    f = spherefun((x, y, z) -> cos(x * y))
    h = spherefun((x, y, z) -> tand(cos(x * y)))
    g = tand(f)
    @test norm(g - h) < tol

    # tanh
    f = spherefun((x, y, z) -> cos(x * y))
    h = spherefun((x, y, z) -> mtanh(cos(x * y)))
    g = tanh(f)
    @test norm(g - h) < tol

    # uminus
    f = spherefun((x, y, z) -> cos(x * y))
    h = spherefun((x, y, z) -> -(cos(x * y)))
    g = -f
    @test norm(g - h) < tol

    # uplus
    f = spherefun((x, y, z) -> cos(x * y))
    h = spherefun((x, y, z) -> +(cos(x * y)))
    g = uplus(f)
    @test norm(g - h) < tol
end

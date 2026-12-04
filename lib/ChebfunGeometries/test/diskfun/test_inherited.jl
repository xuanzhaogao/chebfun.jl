# Port of tests/diskfun/test_inherited.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/inherited" begin
    tol = 1e2 * chebfunpref().cheb2Prefs.chebfun2eps
    # abs
    f = diskfun((x, y) -> -1 + 0 * x)
    h = diskfun((x, y) -> 1 + 0 * x)
    g = abs(f)
    @test norm(g - h) < tol
    # cos
    f = diskfun((x, y) -> cos(x))
    h = diskfun((x, y) -> cos(cos(x)))
    g = cos(f)
    @test norm(g - h) < tol
    # cosh
    f = diskfun((x, y) -> cos(x))
    h = diskfun((x, y) -> cosh(cos(x)))
    g = cosh(f)
    @test norm(g - h) < tol
    # conj
    f = diskfun((x, y) -> x)
    g = conj(f)
    @test norm(f - g) < tol
    # exp
    f = diskfun((x, y) -> cos(x) + sin(y))
    h = diskfun((x, y) -> exp(cos(x) + sin(y)))
    g = exp(f)
    @test norm(g - h) < tol
    # imag
    f = diskfun((x, y) -> x)
    g = imag(f)
    @test norm(g) < tol
    # isequal
    f = diskfun((x, y) -> cos(x))
    g = diskfun((x, y) -> cos(-x))
    @test isequal(f, g)
    f = diskfun((x, y) -> cos(x))
    g = diskfun((x, y) -> cos(x) + 1)
    @test !isequal(f, g)
    # isreal
    f = diskfun((x, y) -> x)
    @test isreal(f)
    f = diskfun((x, y) -> cos(x * y))
    @test isreal(f)
    # iszero
    f = diskfun((x, y) -> 0 * cos(x * y))
    @test iszero(f)
    f = diskfun(zeros(10, 10))
    @test iszero(f)
    # length
    f = diskfun((t, r) -> r^2, "polar")
    m, n = length(f; nargout = 2)
    @test m == 1
    # log
    f = diskfun((x, y) -> exp(x))
    h = diskfun((x, y) -> x)
    g = log(f)
    @test norm(g - h) < tol
    # sin
    f = diskfun((x, y) -> cos(x * y))
    h = diskfun((x, y) -> sin(cos(x * y)))
    g = sin(f)
    @test norm(g - h) < tol
    # sinh
    f = diskfun((x, y) -> cos(x * y))
    h = diskfun((x, y) -> sinh(cos(x * y)))
    g = sinh(f)
    @test norm(g - h) < tol
    # size
    @test size(f, 1) == Inf && size(f, 2) == Inf
    # sqrt
    f = diskfun((x, y) -> cos(x * y)^2)
    h = diskfun((x, y) -> cos(x * y))
    g = sqrt(f)
    @test norm(g - h) < tol
    # tan
    f = diskfun((x, y) -> cos(x * y))
    h = diskfun((x, y) -> tan(cos(x * y)))
    g = tan(f)
    @test norm(g - h) < 10 * tol
    # tand
    f = diskfun((x, y) -> cos(x * y))
    h = diskfun((x, y) -> tand(cos(x * y)))
    g = tand(f)
    @test norm(g - h) < tol
    # tanh
    f = diskfun((x, y) -> cos(x * y))
    h = diskfun((x, y) -> tanh(cos(x * y)))
    g = tanh(f)
    @test norm(g - h) < tol
    # uminus
    f = diskfun((x, y) -> cos(x * y))
    h = diskfun((x, y) -> -(cos(x * y)))
    g = uminus(f)
    @test norm(g - h) < tol
    # uplus
    f = diskfun((x, y) -> cos(x * y))
    h = diskfun((x, y) -> +(cos(x * y)))
    g = uplus(f)
    @test norm(g - h) < tol
end

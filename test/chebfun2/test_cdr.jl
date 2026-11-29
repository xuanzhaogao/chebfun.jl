using Chebfun, Test, LinearAlgebra, Random
using Chebfun: linspace, _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_cdr.m
@testset "chebfun2/cdr" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> cos(x * y))
    x = linspace(-1, 1, 100)
    xx, yy = meshgrid(x)
    C, D, R = cdr(f; nargout = 3)
    err = opnorm(f(xx, yy) - C(x, :) * D * transpose(R(x, :)))
    @test err < tol
    f = chebfun2((x, y) -> cos(x * y), [-3, 4, -1, 10])
    x = linspace(-3, 4, 100)
    y = linspace(-1, 10, 100)
    xx, yy = meshgrid(x, y)
    C, D, R = cdr(f; nargout = 3)
    err = opnorm(f(xx, yy) - C(y, :) * D * transpose(R(x, :)))
    @test err < tol
    d = cdr(f)
    @test norm(diag(D) - vec(d)) < tol
end

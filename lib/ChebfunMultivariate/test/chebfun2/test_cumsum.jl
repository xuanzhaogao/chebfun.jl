using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_cumsum.m
@testset "chebfun2/cumsum" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    # Check cumsum on square domain
    x = chebfun2((x, y) -> x, [-1, 1, -1, 1])
    y = chebfun2((x, y) -> y, [-1, 1, -1, 1])
    @test norm(cumsum(x) - x .* (y + 1)) < tol
    @test norm(cumsum(x, 2) - 0.5 * (x .^ 2 - 1)) < tol
    @test norm(cumsum(y, 2) - y .* (x + 1)) < tol
    @test norm(cumsum(y) - 0.5 * (y .^ 2 - 1)) < tol
    # Check cumsum on rectangular domain
    x = chebfun2((x, y) -> x, [-1.1, 2, -0.2, 3])
    y = chebfun2((x, y) -> y, [-1.1, 2, -0.2, 3])
    @test norm(cumsum(x) - x .* (y + 0.2)) < tol
    @test norm(cumsum(x, 2) - 0.5 * (x .^ 2 - 1.1^2)) < tol
    @test norm(cumsum(y, 2) - y .* (x + 1.1)) < tol
    @test norm(cumsum(y) - 0.5 * (y .^ 2 - 0.2^2)) < tol
    # Check that a double cumsum is a cumsum2
    f = sin((x - 0.1) .* (y + 0.1))
    @test norm(cumsum(cumsum(f), 2) - cumsum2(f)) < tol
    @test norm(cumsum(cumsum(f, 2)) - cumsum2(f)) < tol
end

using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_repeatedArithmetic.m
@testset "chebfun2/repeatedArithmetic" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb2Prefs.chebfun2eps
    # Add 50 functions together:
    f = chebfun2((x, y) -> cos(x * y))
    g = chebfun2(0)
    for jj in 1:50
        g = g + f
    end
    @test norm(g - 50 * f) < 10 * tol
    # Multiply 10 functions together:
    f = chebfun2((x, y) -> cos(x * y))
    g = f
    for jj in 1:10
        g = g .* f
    end
    @test norm(g - f .^ 11) < tol
    # Multiply 20 functions together:
    f = chebfun2((x, y) -> sin(x * y))
    g = f
    for jj in 1:20
        g = g .* f
    end
    @test norm(g - f .^ 21) < tol
    # Near cancellation not causing problems:
    f = chebfun2((x, y) -> cos(x * y))
    g = f + 1e-15 * chebfun2((x, y) -> sin(x * y^2))
    @test norm(f - g) < tol
end

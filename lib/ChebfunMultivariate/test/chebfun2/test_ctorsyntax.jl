using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_ctorsyntax.m
@testset "chebfun2/ctorsyntax" begin
    f = (x, y) -> cos(x) + sin(x * y)  # simple function.
    fstr = "cos(x) + sin(x.*y)" # string version.
    pass = true
    try
        # % Adaptive calls % %
        # Operator way
        chebfun2(f)
        # String
        chebfun2(fstr)
        # With domain.
        chebfun2(f, [-1, 1, 1, 2])
        # Split domain syntax
        chebfun2(f, [-1, 0], [2, 3])
        # Operator only in one variable.
        chebfun2((x, y) -> x)
    catch
        pass = false
    end
    @test pass
    # Test difference ways to make Chebfun2 nonadaptive.
    domain = [-1, 1, -1, 1]
    f = (x, y) -> sin(x * y)
    xx, yy = chebpts2(10, 15, domain)
    g = chebfun2(f.(xx, yy), domain)
    m, n = length(g; nargout = 2)
    @test m == 10 && n == 15
    f = (x, y) -> sin(x * y)
    g = chebfun2(f, [10, 15])
    m, n = length(g; nargout = 2)
    @test m == 10 && n == 15
    f = (x, y) -> sin(x * y)
    g = chebfun2(f, [10, 15], [-2, 1, -2, 1])
    m, n = length(g; nargout = 2)
    @test m == 10 && n == 15
    @test any(g.domain .== [-2, 1, -2, 1])
    f = (x, y) -> sin(x * y)
    g = chebfun2(f, 1)
    @test rank(g) == 1
end

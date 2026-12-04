# Port of tests/diskfun/test_rank.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test
@testset "diskfun/rank" begin
    # Try some pretty functions and ensure k <= min(m,n)
    C = 10
    f = (x, y) -> 1 / (1 + C * ((x - 1)^2 - y^2)^2)
    f = diskfun(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)
    C = 100
    f = (x, y) -> 1 / (1 + C * (x^2 - y^2)^2)
    f = diskfun(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)
    f = (x, y) -> cos(10 * (x^2)) * sin(10 * (x + y^2))
    f = diskfun(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)
    f = (x, y) -> tanh(20 * x) * tanh(10 * y) * cos(50 * x * y + 1)
    f = diskfun(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)
end

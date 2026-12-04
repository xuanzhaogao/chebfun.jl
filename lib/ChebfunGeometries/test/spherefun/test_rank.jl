# Port of tests/spherefun/test_rank.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: mtanh
@testset "spherefun/rank" begin
    pref = chebfunpref()
    # Check that the rank is <= min(m, n):
    C = 10
    f = (x, y, z) -> 1 / (1 + C * (z^2 + (x - 1)^2 - y^2)^2)
    f = spherefun(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)

    C = 100
    f = (x, y, z) -> 1 / (1 + C * ((z - 1)^2 + x^2 - y^2)^2)
    f = spherefun(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)

    f = (x, y, z) -> cos(10 * (x^2 + z)) * sin(10 * (x + y^2))
    f = spherefun(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)

    f = (x, y, z) -> mtanh(20 * x) * mtanh(10 * y) * cos(50 * z * x * y + 1)
    f = spherefun(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)
end

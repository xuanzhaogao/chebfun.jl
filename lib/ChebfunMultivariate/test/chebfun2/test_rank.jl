using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_rank.m
using SpecialFunctions: airyai
@testset "chebfun2/rank" begin
    pref = chebfunpref()
    C = 100
    f = (x, y) -> 1 / (1 + C * (x^2 - y^2)^2)
    f = chebfun2(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)
    C = 100
    f = (x, y) -> 1 / (1 + C * (0.5 - x^2 - y^2)^2)
    f = chebfun2(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)
    C = 1000
    f = (x, y) -> 1 / (1 + C * ((x - 0.5)^2 * (y + 0.5)^2 * (x + 0.5)^2 * (y - 0.5)^2))
    f = chebfun2(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)
    f = (x, y) -> cos(10 * (x^2 + y)) * sin(10 * (x + y^2))
    f = chebfun2(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)
    f = (x, y) -> real(airyai(5 * (x + y^2))) * real(airyai(-5 * (x^2 + y^2)))
    f = chebfun2(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)
    f = (x, y) -> tanh(10 * x) * tanh(10 * y) / tanh(10)^2 + cos(5 * x)
    f = chebfun2(f)
    k = length(f)
    m, n = length(f; nargout = 2)
    @test k <= min(m, n)
end

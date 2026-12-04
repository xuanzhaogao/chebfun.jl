# Port of tests/chebfun3/test_rank.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra
using SpecialFunctions: airyai

@testset "chebfun3/rank" begin
    C = 1
    ff = (x, y, z) -> 1 / (1 + C * (x^2 - y^2 + z^2)^2)
    f = chebfun3(ff)
    r = rank(f)
    m = length(f)
    @test r <= 30
    @test m <= 100

    C = 10
    ff = (x, y, z) -> 1 / (1 + C * (x^2 - y^2 + z^2)^2)
    f = chebfun3(ff)
    r = rank(f)
    m = length(f)
    @test r <= 60
    @test m <= 300

    # (MATLAB airy(z) is Ai(z).)
    ff = (x, y, z) -> real(airyai(5 * (x + y^2 + z^2))) * real(airyai(-5 * (x^2 + y^2 + z^2)))
    f = chebfun3(ff)
    r = rank(f)
    m = length(f)
    @test r <= 60
    @test m <= 200
end

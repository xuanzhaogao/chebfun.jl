# Port of tests/adchebfun/test_lintest_rdivide.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "adchebfun/lintest_rdivide" begin
    # Initialisation
    x = chebfun(x -> x)
    u = adchebfun(x) + 2
    v = adchebfun(x) + 3

    # One variable involved
    w = u / 2
    @test all(w.linearity .== 1)
    w = u ./ (x + 2)
    @test all(w.linearity .== 1)
    w = sin(u) ./ (x + 2)
    @test all(w.linearity .== 0)
    w = 2 ./ u
    @test all(w.linearity .== 0)
    w = x ./ u
    @test all(w.linearity .== 0)
    w = u ./ (u + 2)
    @test all(w.linearity .== 0)

    # Two variables, but still only one in computations
    u = seed(u, 1, 2)
    v = seed(v, 2, 2)
    w = u / 2
    @test all(w.linearity .== [1 1])
    w = u ./ (x + 2)
    @test all(w.linearity .== [1 1])
    w = sin(u) / 2
    @test all(w.linearity .== [0 1])
    w = 2 ./ u
    @test all(w.linearity .== [0 1])
    w = x ./ u
    @test all(w.linearity .== [0 1])
    w = u ./ (u + 2)
    @test all(w.linearity .== [0 1])

    # Combination of variables
    w = u ./ v
    @test all(w.linearity .== [0 0])
    w = sin(u) ./ v
    @test all(w.linearity .== [0 0])
    w = u ./ (u .* v)
    @test all(w.linearity .== [0 0])
end

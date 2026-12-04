using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/misc/test_randnfun2.m
@testset "misc/randnfun2" begin
    Random.seed!(0)
    f = randnfun2(0.1)
    @test abs(mean2(f .^ 2) - 1) < 0.1
    @test abs(mean2(f)) < 0.1
    Random.seed!(0)
    g = randnfun2(0.1, [2, 4, -1, 1])
    @test abs(f(0.5, 0.5) - g(3.5, 0.5)) < 1e-12
    Random.seed!(0)
    h = randnfun2(0.2, [-2, 2, 0, 4])
    @test abs(f(0.5, 0.5) - h(1, 3)) < 1e-12
    f = randnfun2(1e6)
    @test norm(diff(f), "fro") < 1e-4
    Random.seed!(0)
    f = randnfun2(0.1, "trig")
    @test abs(mean2(f .^ 2) - 1) < 0.1
    @test abs(mean2(f)) < 0.1
    Random.seed!(0)
    g = randnfun2(0.1, "trig", [2, 4, -1, 1])
    @test abs(f(0.5, 0.5) - g(3.5, 0.5)) < 1e-12
    Random.seed!(0)
    h = randnfun2("trig", 0.2, [-2, 2, 0, 4])
    @test abs(f(0.5, 0.5) - h(1, 3)) < 1e-12
    f = randnfun2(6, "trig")
    @test norm(diff(f), "fro") == 0
    # test that 'big', as well as 'norm', work
    Random.seed!(0)
    f1 = sqrt(10) * randnfun2(0.1)
    Random.seed!(0)
    f2 = randnfun2(0.1, "big")
    Random.seed!(0)
    f3 = randnfun2(0.1, "norm")
    @test norm(f1 - f2) == 0
    @test norm(f2 - f3) == 0
end

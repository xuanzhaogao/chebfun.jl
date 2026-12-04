# Port of tests/chebtech/test_isempty.m
# (MATLAB `[f, g]` of chebtechs calls horzcat, i.e. Julia `[f g]`.)
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make

@testset "chebtech/isempty" begin
    for testclass in (ChebTech1, ChebTech2)
        f = make(testclass)
        @test isempty(f)

        f = make(testclass, sin)
        @test !isempty(f)

        f = make(testclass, x -> [sin(x), cos(x)])
        @test !isempty(f)

        f = [make(testclass, sin) make(testclass, sin)]
        @test !isempty(f)

        f = [make(testclass) make(testclass)]
        @test isempty(f)
    end
end

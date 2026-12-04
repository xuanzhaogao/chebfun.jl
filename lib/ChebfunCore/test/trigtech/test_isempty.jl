# Port of tests/trigtech/test_isempty.m
using ChebfunCore, Test
using ChebfunCore: make

@testset "trigtech/isempty" begin
    f = make(TrigTech)
    @test isempty(f)

    f = make(TrigTech, x -> sin(200 * pi * x))
    @test !isempty(f)

    f = make(TrigTech, x -> [sin(200 * pi * x), cos(200 * pi * x)])
    @test !isempty(f)

    # ([f g] concatenates columns, as MATLAB's horzcat.)
    f = [make(TrigTech, x -> sin(200 * pi * x)) make(TrigTech, x -> sin(200 * pi * x))]
    @test !isempty(f)

    f = [make(TrigTech) make(TrigTech)]
    @test isempty(f)
end

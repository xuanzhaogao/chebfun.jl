# Port of tests/trigtech/test_any.m
using ChebfunCore, Test
using ChebfunCore: make

@testset "trigtech/any" begin
    # Check behavior for any() down columns.
    @test !any(TrigTech())

    f = make(TrigTech, x -> [sin(pi * x), 0 * x, cos(pi * x)])
    @test any(f) == [1 0 1]

    # Check behavior for any() across rows.
    g = any(f, 2)
    @test g.coeffs == fill(1.0, 1, 1)

    f = make(TrigTech, x -> [0 * x, 0 * x])
    g = any(f, 2)
    @test g.coeffs == fill(0.0, 1, 1)
end

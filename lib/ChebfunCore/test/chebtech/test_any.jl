# Port of tests/chebtech/test_any.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make

@testset "chebtech/any" begin
    for testclass in (ChebTech1, ChebTech2)
        # Check behavior for any() down columns.
        @test !any(testclass())

        f = make(testclass, x -> [sin(x), 0 * x, cos(x)])
        @test any(f) == [true false true]

        # Check behavior for any() across rows.
        g = any(f, 2)
        @test g.coeffs == fill(1.0, 1, 1)

        f = make(testclass, x -> [0 * x, 0 * x])
        g = any(f, 2)
        @test g.coeffs == fill(0.0, 1, 1)
    end
end

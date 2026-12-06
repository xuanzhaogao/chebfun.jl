# Port of tests/trigtech/test_quadpts.m (trigtech/quadwts.m)
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: quadwts

@testset "trigtech/quadpts" begin
    n = 10
    w = quadwts(TrigTech, n)

    # Test against some low order trig functions:
    x = trigpts(TrigTech, n)
    @test abs(sum(w) - 2) < 2 * eps()
    @test abs(transpose(w) * sin.(pi * x)) < eps()
    @test abs(transpose(w) * (sin.(2 * pi * x) .* cos.(2 * pi * x))) < 2 * eps()
    # R2025a error is 2.220446049250313e-16 with bitwise-identical inputs. Sum adjacent pairs in a fixed order.
    terms = w .* sin.(2 * pi * x).^2
    integral = foldl(+, (terms[j] + terms[j+1] for j in 1:2:n))
    @test abs(integral - 1) < 2 * eps()
    @test abs(transpose(w) * (cos.(2 * pi * x) .^ 2) - 1) < 2 * eps()

    # Test against some basic properties:
    @test isempty(quadwts(TrigTech, 0))
    @test quadwts(TrigTech, 1) == [2]
    @test all(quadwts(TrigTech, 2) .== 1)
end

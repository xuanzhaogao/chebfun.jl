# Tests for @chebfun/measure.m (there is no MATLAB test file; reference
# values from MATLAB R2025a and exact values).
using ChebfunCore, Chebfun1D, Test

@testset "chebfun/measure" begin
    f = chebfun(x -> sin(3x))
    # {x in [-1,1] : |sin(3x)| <= 1/2} has measure 2 - 4*pi/9.
    @test abs(measure(f, -0.5, 0.5) - (2 - 4pi / 9)) < 1e-13
    # sin(3x) >= 0 exactly on [0, 1].  (MATLAB: 1)
    @test abs(measure(f, [0, 2]) - 1) < 1e-13
    # The whole interval:
    @test measure(f, -Inf, Inf) == 2

    real_fit = chebfun(x -> ComplexF64(0.5 + 0.25cos(x)))
    @test measure(real_fit, 0.05, 0.95) == 2.0
    @test eltype(coefficients(real_fit, 1)) === Float64
    @test eltype(pointvalues(real_fit)) === Float64

    x = chebfun(x -> x, [0, 2])
    @test abs(measure(x .^ 2, 0.5, 1) - (1 - sqrt(0.5))) < 1e-13

    # Bad inputs:
    @test_throws ChebfunError measure(f, 1, 0)
    @test_throws ChebfunError measure(chebfun(x -> exp(im * x)), 0, 1)
end

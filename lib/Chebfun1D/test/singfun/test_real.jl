# Port of tests/singfun/test_real.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random

@testset "singfun/real" begin
    pref = chebfunpref()

    # Check for empty cases:
    f = singfun()
    @test isempty(real(f))

    # A purely imaginary smooth SINGFUN should not return a SINGFUN
    f = singfun(x -> 1im * sin(x))
    @test !(real(f) isa SingFun)

    # Real smooth.
    f = singfun(x -> exp(x))
    @test isequal(real(f), f.smoothPart)

    # Real with exponents.
    f = singfun(x -> 1 / ((1 + x) * (1 - x)))
    @test isequal(real(f), f)

    # Purely imaginary.
    f = 1im * f
    @test iszero(real(f))

    # Complex smooth part.
    f = singfun(x -> (sin(x) + 1im * cos(x)) / ((1 + x) * (1 - x)))
    g = singfun(x -> sin(x) / ((1 + x) * (1 - x)))
    h = real(f) - g
    @test iszero(h)
end

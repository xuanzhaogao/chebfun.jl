# Port of tests/singfun/test_imag.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: normest

@testset "singfun/imag" begin
    pref = chebfunpref()

    # Check for empty cases:
    f = singfun()
    @test isempty(imag(f))

    # A real smooth SINGFUN should not return a SINGFUN
    f = singfun(x -> sin(x))
    @test !(imag(f) isa SingFun)

    # Imaginary smooth.
    f = singfun(x -> 1im * exp(x))
    @test normest(1im * imag(f) - f.smoothPart) < 10 * eps()

    # Imaginary with exponents.
    f = singfun(x -> 1im / ((1 + x) * (1 - x)))
    @test normest(1im * imag(f) - f) < 10 * eps()

    # Purely real.
    f = 1im * f
    @test iszero(imag(f))

    # Complex smooth part.
    f = singfun(x -> (sin(x) + 1im * cos(x)) / ((1 + x) * (1 - x)))
    g = singfun(x -> cos(x) / ((1 + x) * (1 - x)))
    h = imag(f) - g
    @test iszero(h)
end

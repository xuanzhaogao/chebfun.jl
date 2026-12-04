# Port of tests/singfun/test_conj.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random

@testset "singfun/conj" begin
    pref = chebfunpref()

    # Empty
    f = singfun()
    @test isempty(conj(f))

    # A smooth SINGFUN conjugated should not return a SINGFUN
    f = singfun(x -> sin(x))
    @test !(conj(f) isa SingFun)

    # Real smooth.
    f = singfun(x -> exp(x))
    @test isequal(conj(f), f.smoothPart)

    # Real with exponents.
    f = singfun(x -> 1 / ((1 + x) * (1 - x)))
    @test isequal(conj(f), f)

    # Purely imaginary.
    f = 1im * f
    @test isequal(conj(f), -f)

    # Complex smooth part.
    f = singfun(x -> (sin(x) + 1im * cos(x)) / ((1 + x) * (1 - x)))
    g = singfun(x -> (sin(x) - 1im * cos(x)) / ((1 + x) * (1 - x)))
    h = conj(f) - g
    @test iszero(h)
end

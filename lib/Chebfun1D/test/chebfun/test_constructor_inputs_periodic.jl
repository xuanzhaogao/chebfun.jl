# Port of tests/chebfun/test_constructor_inputs_periodic.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: linspace

@testset "chebfun/constructor_inputs_periodic" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    seedRNG(6178)
    xx = 2 .* rand(100) .- 1

    # Test the vectorise flag:
    ok = try
        chebfun(x -> cos(pi * x)^2, pref, "periodic", "vectorize")
        true
    catch
        false
    end
    @test ok

    # Test that construction over a non-smooth domain fails:
    err = try
        chebfun(x -> cos(pi * x), [-1, 0, 1], "periodic")
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:parseInputs:periodic"

    # Test fixed-length construction:
    f = chebfun(x -> exp(sin(pi * x)), "periodic", 10)
    @test length(f.funs) == 1 && size(f.funs[1], 1) == 10

    # Test equispaced construction:
    f = chebfun(rand(10, 3), "periodic", "equi")
    @test length(f.funs) == 1 && size(f.funs[1], 1) == 10

    # Test construction from coefficients.
    f = chebfun([0.5, 0, 0.5], "periodic", "coeffs")
    @test isequal(f.funs[1].onefun.coeffs, reshape([0.5, 0, 0.5], :, 1))

    # Test construction from numeric string.
    f = chebfun("1", "periodic")
    @test all(feval(f, linspace(-1, 1, 10)) .== 1)

    # Test 'trunc', flag.  (Uses trigcoeffs of the calculus group.)
    @testset "trunc" begin
        f = chebfun(x -> 1 + sin(pi * sin(10 * pi * x)), "periodic", "trunc", 11)
        c = get(f, "coeffs")
        @test abs(1 - c[6]) < eps()
    end

    # Test construction from a chebfun row (transposed chebfun). The result
    # should be a chebfun column (not transposed).
    f = chebfun(x -> cos(pi * x), "trig")'
    g = chebfun(f)
    @test g.isTransposed == false
end

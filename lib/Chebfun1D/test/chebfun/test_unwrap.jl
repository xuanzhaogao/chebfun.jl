# Port of tests/chebfun/test_unwrap.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: unwrap

@testset "chebfun/unwrap" begin
    pref = chebfunpref()

    mysawtooth(x) = mod(x, 2 * pi) - pi

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Test empty case.
    @test isempty(unwrap(chebfun()))                            # pass(1)

    # Check that chebfuns with only one fun aren't unwrapped.
    f = chebfun(x -> exp(x), [-1, 1], pref)
    @test isequal(f, unwrap(f))                                 # pass(2)

    pref.techPrefs.extrapolate = true
    f = chebfun(mysawtooth, [0, 2 * pi, 4 * pi, 6 * pi, 8 * pi], pref)
    uf = unwrap(f)
    @test norm(feval(uf, x) - (x .- pi), Inf) < 10 * vscale(uf) * eps()   # pass(3)

    # Check tol input.
    g = 10 * f
    ug = unwrap(g, 10 * pi)
    @test norm(feval(ug, x) - 10 .* (x .- pi), Inf) < 10 * vscale(ug) * eps()   # pass(4)

    # Check error conditions.
    f = chebfun(x -> [sin(x), cos(x)], [-1, 0, 1])
    @test try
        unwrap(f)
        false
    catch ME
        ME isa ChebfunError || rethrow()     # (show unexpected errors)
        ME.identifier == "CHEBFUN:CHEBFUN:unwrap:array"
    end
    # (pass(5): the @test try ... end above)
end

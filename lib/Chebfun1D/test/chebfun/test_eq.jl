# Port of tests/chebfun/test_eq.m
# (MATLAB f == g is `f .== g` (= eq(f, g)).)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions

@testset "chebfun/eq" begin
    pref = chebfunpref()

    # MATLAB try/catch checking ME.identifier.
    function throws_id(fn, id)
        try
            fn()
            return false
        catch ME
            ME isa ChebfunError || rethrow()     # (show unexpected errors)
            return ME.identifier == id
        end
    end

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Check the empty case.
    f = chebfun(x -> sin(x), [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun()
    @test isempty(f .== g) && isempty(g .== f)                  # pass(1)

    # Check a few simple examples.
    g = chebfun(x -> 0 * x + sqrt(2) / 2, pref)
    h = f .== g

    ind = findall(vec(h.pointValues) .== 1)
    @test !isempty(ind) && all(abs.(h.domain[ind] .- pi / 4) .< 10 * eps())   # pass(2)

    f = chebfun(x -> exp(x), pref)
    g = chebfun(x -> (exp(0.5) - exp(-0.5)) * (x + 0.5) + exp(-0.5), pref)
    h = f .== g

    ind = findall(vec(h.pointValues) .== 1)
    @test norm(h.domain[ind] - [-0.5, 0.5], Inf) < 10 * eps()   # pass(3)

    h = f .== f
    @test (length(h.funs) == 1) && all(feval(h, x) .== 1)       # pass(4)

    h = f .== -f
    @test (length(h.funs) == 1) && all(feval(h, x) .== 0)       # pass(5)

    ## Check an example where eq() does not need to introduce any new breakpoints.
    f = chebfun(x -> exp(x), [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun(x -> (exp(0.5) - exp(-0.5)) * (x + 0.5) + exp(-0.5), pref)
    h = f .== g

    ind = findall(vec(h.pointValues) .== 1)
    @test norm(h.domain[ind] - [-0.5, 0.5], Inf) < 10 * eps()   # pass(6)

    # Check error conditions.
    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun(x -> exp(2 * pi * im * x), [-1, 1], pref)

    @test throws_id(() -> f .== g, "CHEBFUN:CHEBFUN:eq:array")  # pass(7)
    @test throws_id(() -> g .== f, "CHEBFUN:CHEBFUN:eq:array")  # pass(8)

    # Test for singular function:

    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values:
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    f = chebfun(x -> cos(10 * x) / (x - dom[1])^0.6, dom, "exps", [-0.6, 0])
    h = (f .== f)
    hVals = feval(h, x)
    @test !any(hVals .- 1 .!= 0)                                # pass(8)
end

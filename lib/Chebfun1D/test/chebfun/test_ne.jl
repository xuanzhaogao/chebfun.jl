# Port of tests/chebfun/test_ne.m
# (MATLAB f ~= g is `f .!= g` (= ne(f, g)).)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions

@testset "chebfun/ne" begin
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
    @test isempty(f .!= g) && isempty(g .!= f)                  # pass(1)

    # Check a few simple examples.
    g = chebfun(x -> 0 * x + sqrt(2) / 2, pref)
    h = f .!= g
    ind = findall(vec(h.pointValues) .== 0)
    @test !isempty(ind) &&
          all(abs.(h.domain[ind] .- pi / 4) .< 10 * vscale(h) * eps())   # pass(2)

    f = chebfun(x -> exp(x), pref)
    g = chebfun(x -> (exp(0.5) - exp(-0.5)) * (x + 0.5) + exp(-0.5), pref)
    h = f .!= g
    ind = findall(vec(h.pointValues) .== 0)
    @test norm(h.domain[ind] - [-0.5, 0.5], Inf) < 10 * vscale(h) * eps()   # pass(3)

    h = f .!= f
    @test (length(h.funs) == 1) && all(feval(h, x) .== 0)       # pass(4)

    h = f .!= -f
    @test (length(h.funs) == 1) && all(feval(h, x) .== 1)       # pass(5)

    ## Check an example where ne() does not need to introduce any new breakpoints.
    f = chebfun(x -> exp(x), [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun(x -> (exp(0.5) - exp(-0.5)) * (x + 0.5) + exp(-0.5), pref)
    h = f .!= g
    ind = findall(vec(h.pointValues) .== 0)
    @test norm(h.domain[ind] - [-0.5, 0.5], Inf) < 10 * vscale(h) * eps()   # pass(6)

    # Check error conditions.
    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun(x -> exp(2 * pi * im * x), [-1, 1], pref)

    @test throws_id(() -> f .!= g, "CHEBFUN:CHEBFUN:ne:array")  # pass(7)
    @test throws_id(() -> g .!= f, "CHEBFUN:CHEBFUN:ne:array")  # pass(8)

    ## Test for singular function:

    f = chebfun(x -> -sin(x) / (x + 1), "exps", [-1, 0])
    g = (f .!= f)
    @test (g.pointValues[1] == 0) && !any(feval(g, x) .!= 0)    # pass(9)

    ## Test for function defined on unbounded domain:

    # Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2))
    f = chebfun(op, dom, "exps", [2, 2])
    g = (f .!= f)
    gVals = feval(g, x)
    @test !any(gVals .!= 0)                                     # pass(10)
end

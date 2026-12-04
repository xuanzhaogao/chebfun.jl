# Port of tests/chebfun/test_and.m
# (MATLAB logical results compare numerically: `x != 0` etc. in the exact
# values.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: roots

@testset "chebfun/and" begin
    pref = chebfunpref()

    # MATLAB's vectorised evaluation of a pointwise op at the points xs: a
    # Vector for a scalar op, an n x m Matrix for an array-valued op.
    function opvals(op, xs)
        local v = map(op, xs)
        if first(v) isa Number
            local T = mapreduce(typeof, promote_type, v)
            return T.(v)
        end
        return permutedims(reduce(hcat, [vec(collect(z)) for z in v]))
    end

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

    mand(a, b) = Float64((a != 0) & (b != 0))   # MATLAB a & b on numbers

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Check the empty case.
    f = chebfun(sin)
    @test isempty(f & chebfun()) && isempty(chebfun() & f)      # pass(1)

    # Check a few simple examples.
    f = chebfun(x -> sin(x), [-1, -0.5, 0.5, 1], pref)

    g = chebfun(x -> 0 * x)
    h = f & g
    @test all(h.pointValues .== 0) && all(feval(h, x) .== 0)    # pass(2)

    g = chebfun(x -> exp(x))
    h = f & g
    ind = findall(vec(h.pointValues) .== 0)
    @test all(feval(h, x) .== 1) && (length(ind) == 1) &&
          all(abs.(h.domain[ind]) .< 10 * vscale(h) * eps())    # pass(3)

    f = chebfun(x -> [sin(x), cos(x)], pref)
    g = chebfun(x -> [exp(x), 0 * x], pref)

    h = f & g
    h_exact = xs -> opvals(x -> [mand(sin(x), exp(x)), 0 * x], xs)
    err = feval(h, x) - h_exact(x)
    @test (norm(vec(err), Inf) == 0) && h.pointValues == [1 0; 0 0; 1 0]   # pass(4)

    h = transpose(f) & transpose(g)
    h_exact = xs -> permutedims(opvals(x -> [mand(sin(x), exp(x)), 0 * x], xs))
    err = feval(h, x) - h_exact(x)
    @test (norm(vec(err), Inf) == 0) && h.pointValues == [1 0; 0 0; 1 0]   # pass(5)

    # Check error conditions.
    f = chebfun(x -> sin(x))
    g = chebfun(x -> [sin(x), exp(x)])
    @test throws_id(() -> f & g, "CHEBFUN:CHEBFUN:and:dims")    # pass(6)

    f = chebfun(x -> sin(x))
    g = chebfun(x -> cos(x), [-2, 7])
    @test throws_id(() -> f & g, "CHEBFUN:CHEBFUN:and:doms")    # pass(7)

    ## Test for singular functions:

    # define the domain:
    dom = [-2.0, 7.0]

    op = x -> sin(30 * x) / ((x - dom[1]) * (x - dom[2]))
    f = chebfun(op, dom, "exps", [-1, -1], "splitting", "on")
    g = chebfun(x -> x^2 + 1, dom, "splitting", "on")
    h1 = f & f
    h2 = f & g

    # check values:

    # Generate a few random points to use as test values:
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    fval = feval(h1, x)
    err = fval .- 1
    @test !any(err .!= 0)                                       # pass(8)

    r = roots(f)
    @test !any(h1(r) .!= 0)                                     # pass(9)

    fval = feval(h2, x)
    err = fval .- 1
    @test !any(err .!= 0)                                       # pass(10)
    @test !any(h2(r) .!= 0)                                     # pass(11)

    ## Test for function defined on unbounded domain:

    # Set the domain:
    dom = [1, Inf]
    domCheck = [1, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> 1 / x
    f = chebfun(op, dom)
    g = chebfun(x -> 0 * x, dom)
    h = f & g
    hVals = feval(h, x)
    @test !any(hVals .!= 0)                                     # pass(12)
end

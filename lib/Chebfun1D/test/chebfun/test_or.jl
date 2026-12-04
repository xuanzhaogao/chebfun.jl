# Port of tests/chebfun/test_or.m
# (MATLAB logical results compare numerically: `x != 0` etc. in the exact
# values.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: roots, logical

@testset "chebfun/or" begin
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

    mor(a, b) = Float64((a != 0) | (b != 0))    # MATLAB a | b on numbers

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Check the empty case.
    f = chebfun(sin)
    @test isempty(f | chebfun()) && isempty(chebfun() | f)      # pass(1)

    # Check a few simple examples.
    f = chebfun(x -> sin(x), [-1, -0.5, 0.5, 1], pref)

    g = chebfun(x -> 0 * x)
    h = f | g
    ind = findall(vec(h.pointValues) .== 0)
    @test all(feval(h, x) .== 1) && (length(ind) == 1) &&
          all(abs.(h.domain[ind]) .< 10 * vscale(h) * eps())    # pass(2)

    g = chebfun(x -> exp(x))
    h = f | g
    @test vec(h.pointValues) == [1, 1] && all(feval(h, x) .== 1)   # pass(3)

    f = chebfun(x -> [sin(x), cos(x)], pref)
    g = chebfun(x -> [0 * x, exp(x)], pref)

    h = f | g
    h_exact = xs -> opvals(x -> [mor(sin(x), 0 * x), 0 * x + 1], xs)
    err = feval(h, x) - h_exact(x)
    @test (norm(vec(err), Inf) == 0) && h.pointValues == [1 1; 0 1; 1 1]   # pass(4)

    h = transpose(f) | transpose(g)
    h_exact = xs -> permutedims(opvals(x -> [mor(sin(x), 0 * x), 0 * x + 1], xs))
    err = feval(h, x) - h_exact(x)
    @test (norm(vec(err), Inf) == 0) && h.pointValues == [1 1; 0 1; 1 1]   # pass(5)

    # Check error conditions.
    f = chebfun(x -> sin(x))
    g = chebfun(x -> [sin(x), exp(x)])
    @test throws_id(() -> f | g, "CHEBFUN:CHEBFUN:or:dims")     # pass(6)

    f = chebfun(x -> sin(x))
    g = chebfun(x -> cos(x), [-2, 7])
    @test throws_id(() -> f | g, "CHEBFUN:CHEBFUN:or:doms")     # pass(7)

    ## Test for singular function:

    # define the domain:
    dom = [-2.0, 7.0]

    op = x -> sin(30 * x) / ((x - dom[1]) * (x - dom[2]))
    f = chebfun(op, dom, "exps", [-1, -1], "splitting", "on")
    g = chebfun(x -> 0 * x, dom, "splitting", "on")
    h1 = f | f
    h2 = f | g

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

    r = roots(f)
    @test !any(h2(r) .!= 0)                                     # pass(11)

    ## Test for function defined on unbounded domain:

    # Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, 0, 3 * pi]
    domCheck = [-1e6, 3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Blow-up function:
    op = x -> 5 + exp(x^3)
    opExact = x -> Float64(op(x) != 0)      # MATLAB logical(op(x))
    f = chebfun(Any[op, 0], dom)
    g = chebfun(x -> 0 * x, dom[[1, 3]])
    h = logical(f)
    hVals = feval(h, x)
    hExact = opExact.(x)
    err = hVals - hExact
    @test !any(err .!= 0) && vec(h.pointValues) == [1, 1, 0]   # pass(12)
end

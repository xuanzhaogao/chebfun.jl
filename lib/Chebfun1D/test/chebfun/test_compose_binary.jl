# Port of tests/chebfun/test_compose_binary.m
# (Binary ops are scalar Julia functions applied pointwise; the exact values
# on the test points are op.(f_exact values, g_exact values).  MATLAB
# isequal of numeric arrays is `==` (same size, -0 == 0).  MATLAB norm(A, inf)
# of a matrix is the max row sum: mnorm.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: quasimatrix
using ChebfunCore: mnorm

@testset "chebfun/compose_binary" begin
    # Get preferences.
    pref = chebfunpref()

    # Create preference structure with splitting enabled.
    pref_split = copy(pref)
    pref_split.splitting = true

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

    # Test composition with binary operators.
    function test_one_compose_binary(f_exact, fdom, g_exact, gdom, op, pref)
        # Random points to use as test values.
        Random.seed!(7681)
        local xr = 2 .* rand(100) .- 1

        local f = chebfun(f_exact, fdom, pref)
        local g = chebfun(g_exact, gdom, pref)
        local h = compose(f, op, g, pref)
        local h_exact = xs -> op.(opvals(f_exact, xs), opvals(g_exact, xs))
        local dom = float.(sort(unique(vcat(fdom, gdom))))    # MATLAB union(fdom, gdom)
        local xs = ((dom[end] - dom[1]) / 2) .* xr .+ dom[1] .+ (dom[end] - dom[1]) / 2
        local err = mnorm(feval(h, xs) - h_exact(xs), Inf)
        return (err < 20 * vscale(h) * eps()) && (h_exact(dom) == feval(h, dom))
    end

    # Test composition with binary operators.
    function test_one_compose_binary_quasi(f_exact, fdom, g_exact, gdom, op, pref)
        # Random points to use as test values.
        Random.seed!(7681)
        local xr = 2 .* rand(100) .- 1

        local f = chebfun(f_exact, fdom, pref)
        local g = chebfun(g_exact, gdom, pref)
        local fq = quasimatrix(f_exact, fdom, pref)
        local gq = quasimatrix(g_exact, gdom, pref)

        local h_exact = xs -> op.(opvals(f_exact, xs), opvals(g_exact, xs))
        local dom = float.(sort(unique(vcat(fdom, gdom))))    # MATLAB union(fdom, gdom)
        local xs = ((dom[end] - dom[1]) / 2) .* xr .+ dom[1] .+ (dom[end] - dom[1]) / 2

        local h, err
        local res = Bool[]

        h = compose(f, op, gq, pref)
        err = mnorm(feval(h, xs) - h_exact(xs), Inf)
        push!(res, (err < 20 * vscale(h) * eps()) && (h_exact(dom) == feval(h, dom)))

        h = compose(fq, op, g, pref)
        err = mnorm(feval(h, xs) - h_exact(xs), Inf)
        push!(res, (err < 20 * vscale(h) * eps()) && (h_exact(dom) == feval(h, dom)))

        h = compose(fq, op, gq, pref)
        err = mnorm(feval(h, xs) - h_exact(xs), Inf)
        push!(res, (err < 20 * vscale(h) * eps()) && (h_exact(dom) == feval(h, dom)))
        return res
    end

    # Smooth operator with smooth functions.
    @test test_one_compose_binary(x -> cos(2 * (x + 0.2)), [-1, 1],
                                  x -> sin(x - 0.1), [-1, 1], (x, y) -> x * y, pref)   # pass(1)

    # Smooth operator with smooth functions, non-default domain.
    @test test_one_compose_binary(x -> cos(2 * (x + 0.2)), [-2, 7],
                                  x -> sin(x - 0.1), [-2, 7], (x, y) -> x^2 - y^2, pref)   # pass(2)

    # Smooth operator with one non-smooth function input.
    @test test_one_compose_binary(x -> cos(2 * (x + 0.2)), [-1, 1],
                                  x -> abs(x - 0.1), [-1, 0.1, 1], (x, y) -> sin(x * y), pref)   # pass(3)

    # Non-smooth operator with smooth functions, splitting enabled.
    @test test_one_compose_binary(x -> cos(2 * (x + 0.2)), [-1, 1],
                                  x -> sin(x - 0.1), [-1, 1], (x, y) -> abs(x * y), pref_split)   # pass(4)

    # Non-smooth operator with one non-smooth function input.
    @test test_one_compose_binary(x -> cos(2 * (x + 0.2)), [-1, 1],
                                  x -> abs(x - 0.1), [-1, 0.1, 1],
                                  (x, y) -> cos(abs(x * y) - 0.1), pref_split)   # pass(5)

    # Test array-valued chebfun.
    @test test_one_compose_binary(x -> [cos(2 * (x + 0.2)), sin(2 * (x - 0.1))], [-1, 1],
                                  x -> [exp(x), 1 / (1 + 25 * (x - 0.1)^2)], [-1, 1],
                                  (x, y) -> x + 2 * y, pref)   # pass(6)

    # Test quasimatrix.
    r = test_one_compose_binary_quasi(x -> [cos(2 * (x + 0.2)), sin(2 * (x - 0.1))], [-1, 1],
                                      x -> [exp(x), 1 / (1 + 25 * (x - 0.1)^2)], [-1, 1],
                                      (x, y) -> x + 2 * y, pref)
    @test r[1]                          # pass(7)
    @test r[2]                          # pass(8)
    @test r[3]                          # pass(9)

    ## Test for singular function:
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    f = chebfun(x -> sin(20 * x) / (x - dom[1]), dom, "exps", [-1, 0])
    g = chebfun(x -> x^2 / (x - dom[1]), dom, "exps", [-1, 0])
    h = compose(f, +, g)
    hVals = feval(h, x)
    oph = x -> (sin(20 * x) + x^2) / (x - dom[1])
    hExact = oph.(x)
    err = hVals - hExact
    @test (norm(err, Inf) < 1e6 * vscale(h) * eps()) &&
          (oph(dom[2]) == feval(h, dom[2]))                     # pass(10)

    ## Compose two functions defined on an unbounded domain, i.e. F + G:

    # Set the domain:
    dom = [0, Inf]
    domCheck = [0, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    opf = x -> exp(-x)
    opg = x -> x * exp(-x)
    oph = x -> (x + 1) * exp(-x)
    f = chebfun(opf, dom)
    g = chebfun(opg, dom)
    h = compose(f, +, g)
    hVals = feval(h, x)
    hExact = oph.(x)
    err = hVals - hExact
    @test norm(err, Inf) < 1e1 * eps() * get(h, "vscale")      # pass(11)
end

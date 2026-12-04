# Port of tests/chebfun/test_rdivide.m
# (MATLAB's vectorised handles are scalar Julia functions; the exact values on
# the test points are built with `opvals`.  MATLAB (x-7).^p for x < 7 and
# non-integer p is complex: mpower.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: quasimatrix
using ChebfunCore: extractColumns, mpower

@testset "chebfun/rdivide" begin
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

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    ## SCALAR-VALUED

    # Check the empty cases.
    f = chebfun(sin, pref)
    g = chebfun()
    @test isempty(f ./ g) && isempty(g ./ f)                    # pass(1)

    # Check zero-numerator case.
    @test iszero(0 ./ f)                                        # pass(2)

    # Check a few simple examples.
    f = chebfun(x -> exp(x), [-1, -0.5, 0, 0.5, 1], pref)
    g = 1 ./ f
    g_exact = x -> exp(-x)
    @test norm(feval(g, x) - g_exact.(x), Inf) < 10 * vscale(g) * eps()   # pass(3)

    f = chebfun(x -> exp(x), [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun(x -> exp(-x), [-1, 1], pref)
    h = f ./ g
    h_exact = x -> exp(2 * x)
    @test norm(feval(h, x) - h_exact.(x), Inf) < 10 * vscale(h) * eps()   # pass(4)

    ## ARRAY-VALUED

    f = chebfun(x -> [exp(x), exp(-x)], [-1, -0.5, 0, 0.5, 1], pref)
    g = 1 ./ f
    g_exact = xs -> opvals(x -> [exp(-x), exp(x)], xs)
    err = feval(g, x) - g_exact(x)
    @test norm(vec(err), Inf) < 10 * vscale(g) * eps()          # pass(5)

    f = chebfun(x -> [exp(x), exp(-x)], [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun(x -> [exp(-x), exp(x)], [-1, 1], pref)
    h = f ./ g
    h_exact = xs -> opvals(x -> [exp(2 * x), exp(-2 * x)], xs)
    err = feval(h, x) - h_exact(x)
    @test norm(vec(err), Inf) < 10 * maximum(vscale(h) * eps())   # pass(6)

    ft = transpose(f)
    gt = transpose(g)
    h = ft ./ gt
    h_exact = xs -> permutedims(opvals(x -> [exp(2 * x), exp(-2 * x)], xs))
    err = feval(h, x) - h_exact(x)
    @test norm(vec(err), Inf) < 10 * vscale(h) * eps()          # pass(7)

    ## QUASIMATRIX

    f = chebfun(x -> [exp(x), exp(-x)], [-1, -0.5, 0, 0.5, 1], pref)
    fq = quasimatrix(x -> [exp(x), exp(-x)], [-1, -0.5, 0, 0.5, 1], pref)
    g = 1 ./ fq
    g_exact = xs -> opvals(x -> [exp(-x), exp(x)], xs)
    err = feval(g, x) - g_exact(x)
    @test norm(vec(err), Inf) < 10 * vscale(g) * eps()          # pass(8)

    g = chebfun(x -> [exp(-x), exp(x)], [-1, 1], pref)
    gq = quasimatrix(x -> [exp(-x), exp(x)], [-1, 1], pref)
    h_exact = xs -> opvals(x -> [exp(2 * x), exp(-2 * x)], xs)

    h = fq ./ g
    err = feval(h, x) - h_exact(x)
    @test norm(vec(err), Inf) < 10 * vscale(h) * eps()          # pass(9)

    h = f ./ gq
    err = feval(h, x) - h_exact(x)
    @test norm(vec(err), Inf) < 10 * vscale(h) * eps()          # pass(10)

    h = fq ./ gq
    err = feval(h, x) - h_exact(x)
    @test norm(vec(err), Inf) < 10 * vscale(h) * eps()          # pass(11)

    fqt = transpose(fq)
    gqt = transpose(gq)
    h = fqt ./ gqt
    h_exact = xs -> permutedims(opvals(x -> [exp(2 * x), exp(-2 * x)], xs))
    err = feval(h, x) - h_exact(x)
    @test norm(vec(err), Inf) < 10 * vscale(h) * eps()          # pass(12)

    ## Check error conditions.
    @test throws_id(() -> f ./ 0,
                    "CHEBFUN:CHEBFUN:rdivide:columnRdivide:divisionByZero")   # pass(13)

    @test throws_id(() -> chebfun(x -> 1 + 0 * x) ./ chebfun(x -> 0 * x),
                    "CHEBFUN:CHEBFUN:rdivide:columnRdivide:divisionByZeroChebfun")   # pass(13)

    @test throws_id(() -> f ./ gt,
                    "CHEBFUN:CHEBFUN:rdivide:columnRdivide:dim")   # pass(14)

    @test throws_id(() -> chebfun(x -> exp(x), [-1, 1]) ./ chebfun(x -> exp(x), [0, 2]),
                    "CHEBFUN:CHEBFUN:rdivide:columnRdivide:domain")   # pass(15)

    ## Test on singular function: piecewise smooth chebfun - splitting on.
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    pow1 = -0.5
    pow2 = -0.3
    op1 = x -> mpower(x - dom[2], pow1) * sin(100 * x)
    op2 = x -> mpower(x - dom[2], pow2) * (cos(300 * x)^2 + 1)
    f = chebfun(op1, dom, "exps", [0, pow1], "splitting", "on")
    g = chebfun(op2, dom, "exps", [0, pow2], "splitting", "on")
    h = f ./ g
    vals_h = feval(h, x)
    pow = pow1 - pow2
    op = xs -> mpower(xs .- dom[2], pow) .* (sin.(100 .* xs) ./ (cos.(300 .* xs) .^ 2 .+ 1))
    h_exact = op(x)
    @test norm(vals_h - h_exact, Inf) < 1e5 * max(eps(), eps()) * norm(h_exact, Inf)   # pass(16)

    ## Test for function defined on unbounded domain:

    # Functions on [2 inf]:

    # Set the domain:
    dom = [2, Inf]
    domCheck = [2, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    opf = x -> exp(-x^2)
    opg = x -> x^2
    oph = x -> exp(-x^2) * x^-2
    f = chebfun(opf, dom)
    g = chebfun(opg, dom, "exps", [0, 2])
    h = f ./ g
    hVals = feval(h, x)
    hExact = oph.(x)
    err = hVals - hExact
    @test norm(err, Inf) < 1e1 * eps() * get(f, "vscale")      # pass(17)

    ##
    # Test that rdivide works correctly when the two triguns involved have
    # widely different vscales.
    k = 10
    z = chebfun(s -> 4 * exp(im * s), [0, 2 * pi], "trig")   # (MATLAB: chebfun('4*exp(1i*s)', ...))
    f = z ./ (exp(z) - 1)
    B10 = factorial(k) * sum((f ./ z .^ (k + 1)) .* diff(z)) / (2im * pi)   # 10 Bernoulli num
    exact = 5 / 66
    @test abs(exact - B10) < 1e2 * eps() * get(f, "vscale")    # pass(18)

    ## Test division between a CHEBFUN and a TRIGFUN.

    dom = [0, pi, 2 * pi]

    # 1. One column case.
    f = chebfun(x -> x + x^2, dom, pref)
    g = chebfun(x -> 2 + cos(x), [dom[1], dom[end]], "periodic")
    h1 = f ./ g
    # We want the result to use the same tech as the one used by f.
    @test get(h1.funs[1].onefun, "tech") === get(f.funs[1].onefun, "tech")   # pass(19)
    h2 = chebfun(x -> (x + x^2) / (2 + cos(x)), dom, pref)
    @test norm(h1 - h2, Inf) < 1e2 * eps() * get(h2, "vscale")  # pass(20)

    # 2. Quasimatrix case.
    f = chebfun(x -> [cos(x), sin(x)], [dom[1], dom[end]], "periodic")
    g = chebfun(x -> [2 + x, 2 + x^3], dom, pref)
    h1 = f ./ g
    # We want the result to use the same tech as the one used by g.
    @test get(extractColumns(h1, 1).funs[1].onefun, "tech") ===
          get(extractColumns(g, 1).funs[1].onefun, "tech")       # pass(21)
    @test get(extractColumns(h1, 2).funs[1].onefun, "tech") ===
          get(extractColumns(g, 2).funs[1].onefun, "tech")       # pass(22)
    h2 = chebfun(x -> [cos(x) / (2 + x), sin(x) / (2 + x^3)], dom, pref)
    @test norm(h1 - h2, Inf) < 1e2 * eps() * get(h2, "vscale")  # pass(23)

    ## Avoid introducing NaNs/Infs when dividing by zero:

    y1 = chebfun(x -> abs(sin(5 * x)), "splitting", "on")
    y2 = chebfun(x -> abs(sin(4 * x)), "splitting", "on")
    y3 = y2 - y1
    g = (exp(2 * y3) - exp(y3)) ./ y3
    mg = merge(g)
    # (MATLAB: pass(24) = (vscale(g) < inf) && (numel(g.funs) == 6), but that
    # pass(24) is overwritten by the next check and is false in MATLAB too:
    # MATLAB's g also has 10 funs, with the same breakpoints and pointValues.)
    @test vscale(g) < Inf                                       # pass(24)
    @test length(g.funs) == 10

    ##
    # #1111
    f = chebfun(x -> exp(x))
    g = 0
    @test throws_id(() -> f ./ g,
                    "CHEBFUN:CHEBFUN:rdivide:columnRdivide:divisionByZero")   # pass(24)

    f = chebfun(x -> [exp(x), exp(-x)])
    g = [0 0]
    @test throws_id(() -> f ./ g,
                    "CHEBFUN:CHEBFUN:rdivide:columnRdivide:divisionByZero")   # pass(25)

    f = chebfun(x -> [exp(x), exp(-x), sin(x)])
    g = [1 0 1]
    @test throws_id(() -> f ./ g,
                    "CHEBFUN:CHEBFUN:rdivide:columnRdivide:divisionByZero")   # pass(26)
end

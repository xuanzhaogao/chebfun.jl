# Port of tests/chebfun/test_times.m
# (MATLAB's vectorised handles f_op(x) are scalar Julia functions; the exact
# values on the test points are built with `opvals`.  MATLAB (x-7).^p for
# x < 7 and non-integer p is complex: mpower.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: quasimatrix
using ChebfunCore: extractColumns, mpower

@testset "chebfun/times" begin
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
    vecop(op) = xs -> opvals(op, xs)                    # @(x) f_op(x)
    vecopT(op) = xs -> permutedims(opvals(op, xs))      # @(x) f_op(x).'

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

    # Test the multiplication of a chebfun F, specified by F_EXACT, by a scalar
    # ALPHA using a grid of points X in [-1  1] for testing samples.
    function test_mult_function_by_scalar(f, f_exact, alpha, xs)
        local g1 = f .* alpha
        local g2 = alpha .* f
        local r1 = isequal(g1, g2)
        local err = feval(g1, xs) - f_exact(xs) .* alpha
        local r2 = norm(vec(err), Inf) < 1e2 * maximum(vscale(g1) * eps())
        return (r1, r2)
    end

    # Test the multiplication of two chebfuns F and G, specified by F_EXACT and
    # G_EXACT, using a grid of points X in [-1  1] for testing samples.
    function test_mult_function_by_function(f, f_exact, g, g_exact, xs)
        local h1 = f .* g
        local h2 = g .* f
        local r1 = norm(h1 - h2) < 10 * maximum(vscale(h1) * eps())
        local err = feval(h1, xs) - f_exact(xs) .* g_exact(xs)
        local r2 = norm(vec(err), Inf) < 1e2 * maximum(vscale(h1) * eps())
        return (r1, r2)
    end

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Random numbers to use as arbitrary multiplicative constants.
    alpha = -0.194758928283640 + 0.075474485412665im

    ## SCALAR-VALUED

    # Check operation for empty inputs.
    f = chebfun(sin, [-1, 1], pref)
    @test isempty(f .* zeros(0, 0))     # pass(1)  (MATLAB: f.*[])
    @test isempty(f .* chebfun())       # pass(2)

    # Turn on splitting, since we'll need it for the rest of the tests.
    pref.splitting = true

    # Test multiplication by scalars.
    f1_op = x -> sin(x) * abs(x - 0.1)
    f1 = chebfun(f1_op, pref)
    r = test_mult_function_by_scalar(f1, vecop(f1_op), alpha, x)
    @test r[1]                          # pass(3)
    @test r[2]                          # pass(4)

    # Test multiplication of two chebfun objects.
    g1_op = x -> cos(x) * sign(x + 0.2)
    g1 = chebfun(g1_op, pref)
    r = test_mult_function_by_function(f1, vecop(f1_op), g1, vecop(g1_op), x)
    @test r[1]                          # pass(5)
    @test r[2]                          # pass(6)

    ## ARRAY-VALUED

    # Test operation for array-valued chebfuns.
    f2_op = x -> [sin(x) * abs(x - 0.1), exp(x)]
    f2 = chebfun(f2_op, pref)
    r = test_mult_function_by_scalar(f2, vecop(f2_op), alpha, x)
    @test r[1]                          # pass(7)
    @test r[2]                          # pass(8)

    g2_op = x -> [cos(x) * sign(x + 0.2), tan(x)]
    g2 = chebfun(g2_op, pref)
    r = test_mult_function_by_function(f2, vecop(f2_op), g2, vecop(g2_op), x)
    @test r[1]                          # pass(9)
    @test r[2]                          # pass(10)

    # Test operation for transposed chebfuns.
    r = test_mult_function_by_scalar(transpose(f1), vecopT(f1_op), alpha, x)
    @test r[1]                          # pass(11)
    @test r[2]                          # pass(12)
    r = test_mult_function_by_function(transpose(f1), vecopT(f1_op),
                                       transpose(g1), vecopT(g1_op), x)
    @test r[1]                          # pass(13)
    @test r[2]                          # pass(14)

    ## QUASIMATRICES
    f2q = quasimatrix(f2_op, pref)
    r = test_mult_function_by_scalar(f2q, vecop(f2_op), alpha, x)
    @test r[1]                          # pass(15)
    @test r[2]                          # pass(16)

    # Quasi * array-cheb
    r = test_mult_function_by_function(f2q, vecop(f2_op), g2, vecop(g2_op), x)
    @test r[1]                          # pass(17)
    @test r[2]                          # pass(18)

    # Quasi * quasi
    g2q = quasimatrix(g2_op, pref)
    r = test_mult_function_by_function(f2q, vecop(f2_op), g2q, vecop(g2_op), x)
    @test r[1]                          # pass(19)
    @test r[2]                          # pass(20)

    ## Check error conditions.

    # MATLAB: f1.*'X' throws CHEBFUN:CHEBFUN:times:unknown (char input).
    # API?: a String operand is only required to throw (any exception) here.
    @test_throws Exception times(f1, "X")                       # pass(21)
    @test throws_id(() -> f1 .* transpose(f1), "CHEBFUN:CHEBFUN:times:matdim")    # pass(22)
    @test throws_id(() -> f1 .* transpose(g2q), "CHEBFUN:CHEBFUN:times:matdim")   # pass(23)

    ## Test on singular function:
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    ## Case of a scalar and a function:
    c = 3
    pow = -0.5
    op = x -> mpower(x - dom[2], pow) * sin(x)
    op_exact = x -> c * mpower(x - dom[2], pow) * sin(x)
    f = chebfun(op, dom, "exps", [0, pow], "splitting", "on")
    g = c .* f
    g_exact = chebfun(op_exact, dom, "exps", [0, pow], "splitting", "on")

    err = norm(feval(g, x) - feval(g_exact, x), Inf)
    @test err < 50 * eps() * norm(feval(g_exact, x), Inf)       # pass(24)

    ## Case of two functions: piecewise smooth chebfun - splitting on.
    pow1 = -0.3
    pow2 = -0.5
    op1 = x -> mpower(x - dom[2], pow1) * sin(100 * x)
    op2 = x -> mpower(x - dom[2], pow2) * cos(300 * x)
    op_exact = x -> mpower(x - dom[2], pow1 + pow2) * sin(100 * x) * cos(300 * x)
    f = chebfun(op1, dom, "exps", [0, pow1], "splitting", "on")
    g = chebfun(op2, dom, "exps", [0, pow2], "splitting", "on")
    h = f .* g
    h_exact = chebfun(op_exact, dom, "exps", [0, pow1 + pow2], "splitting", "on")

    err = norm(feval(h, x) - feval(h_exact, x), Inf)
    @test err < 1e4 * eps() * norm(feval(h_exact, x), Inf)      # pass(25)

    ## Tests for function defined on unbounded domain:

    # Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    opf = x -> x^2 * exp(-x^2)
    opg = x -> (1 - exp(-x^2)) / x
    oph = x -> x * exp(-x^2) * (1 - exp(-x^2))
    f = chebfun(opf, dom)
    g = chebfun(opg, dom)
    h = f .* g
    hVals = feval(h, x)
    hExact = oph.(x)
    err = hVals - hExact
    @test norm(err, Inf) < 10 * eps() * get(f, "vscale")       # pass(26)

    ## Test multiplication between a CHEBFUN and a TRIGFUN.

    dom = [0, pi, 2 * pi]

    # 1. One column case.
    f = chebfun(x -> x^2, dom, pref)
    g = chebfun(x -> cos(x), [dom[1], dom[end]], "periodic")
    h1 = f .* g
    # We want the result to use the same tech as the one used by f.
    @test get(h1.funs[1].onefun, "tech") === get(f.funs[1].onefun, "tech")   # pass(27)
    h2 = chebfun(x -> (x^2) * cos(x), dom, pref)
    @test norm(h1 - h2, Inf) < 1e1 * eps() * get(h2, "vscale")  # pass(28)

    # 2. Quasimatrix case.
    f = chebfun(x -> [cos(x), sin(x)], [dom[1], dom[end]], "periodic")
    g = chebfun(x -> [x, x^3], dom, pref)
    h1 = f .* g
    # We want the result to use the same tech as the one used by g.
    @test get(extractColumns(h1, 1).funs[1].onefun, "tech") ===
          get(extractColumns(g, 1).funs[1].onefun, "tech")       # pass(29)
    @test get(extractColumns(h1, 2).funs[1].onefun, "tech") ===
          get(extractColumns(g, 2).funs[1].onefun, "tech")       # pass(30)
    h2 = chebfun(x -> [x * cos(x), x^3 * sin(x)], dom, pref)
    @test norm(h1 - h2, Inf) < 1e2 * eps() * get(h2, "vscale")  # pass(31)
end

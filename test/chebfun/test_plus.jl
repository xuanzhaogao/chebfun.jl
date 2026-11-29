# Port of tests/chebfun/test_plus.m
# (MATLAB's vectorised handles f_op(x) are scalar Julia functions; the exact
# values on the test points are built with `opvals`.  MATLAB norm(A, inf) of a
# matrix is the max row sum: mnorm.)
using Chebfun, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun: quasimatrix, extractColumns, mpower, mnorm

@testset "chebfun/plus" begin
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

    # Test the addition of a chebfun F, specified by F_EXACT, to a scalar ALPHA
    # using a grid of points X in the domain of F for testing samples.
    function test_add_function_to_scalar(f, f_exact, alpha, xs)
        local g1 = f + alpha
        local g2 = alpha + f
        local r1 = isequal(g1, g2)
        local g_exact = f_exact(xs) .+ alpha
        local r2 = mnorm(feval(g1, xs) - g_exact, Inf) < 10 * vscale(g1) * eps()
        return (r1, r2)
    end

    # Test the addition of two chebfun objects F and G, specified by F_EXACT and
    # G_EXACT, using a grid of points X in the domain of F and G.
    function test_add_function_to_function(f, f_exact, g, g_exact, xs)
        local h1 = f + g
        local h2 = g + f
        local r1 = isequal(h1, h2)
        local h_exact = f_exact(xs) + g_exact(xs)
        local r2 = mnorm(feval(h1, xs) - h_exact, Inf) < 1e2 * vscale(h1) * eps()
        return (r1, r2)
    end

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # A random number to use as an arbitrary additive constant.
    alpha = -0.194758928283640 + 0.075474485412665im

    # Check behavior for empty arguments.
    f = chebfun(x -> sin(x), pref)
    g = chebfun()
    @test isempty(f + zeros(0, 0))      # pass(1)  (MATLAB: f + [])
    @test isempty(f + g)                # pass(2)

    # Turn on splitting, since we'll need it for the rest of the tests.
    pref.splitting = true

    ## Test addition with scalars.
    f1_op = x -> sin(x) * abs(x - 0.1)
    f1 = chebfun(f1_op, pref)
    r = test_add_function_to_scalar(f1, vecop(f1_op), alpha, x)
    @test r[1]                          # pass(3)
    @test r[2]                          # pass(4)

    ## Test addition of two chebfun objects.
    g1_op = x -> cos(x) * sign(x + 0.2)
    g1 = chebfun(g1_op, pref)
    r = test_add_function_to_function(f1, vecop(f1_op), g1, vecop(g1_op), x)
    @test r[1]                          # pass(5)
    @test r[2]                          # pass(6)

    # Test operation for array-valued chebfuns.
    f2_op = x -> [sin(x) * abs(x - 0.1), exp(x)]
    f2 = chebfun(f2_op, pref)
    r = test_add_function_to_scalar(f2, vecop(f2_op), alpha, x)
    @test r[1]                          # pass(7)
    @test r[2]                          # pass(8)

    g2_op = x -> [cos(x) * sign(x + 0.2), tan(x)]
    g2 = chebfun(g2_op, pref)
    r = test_add_function_to_function(f2, vecop(f2_op), g2, vecop(g2_op), x)
    @test r[1]                          # pass(9)
    @test r[2]                          # pass(10)

    # Test operation for transposed chebfuns.
    r = test_add_function_to_scalar(transpose(f1), vecopT(f1_op), alpha, x)
    @test r[1]                          # pass(11)
    @test r[2]                          # pass(12)
    r = test_add_function_to_function(transpose(f1), vecopT(f1_op),
                                      transpose(g1), vecopT(g1_op), x)
    @test r[1]                          # pass(13)
    @test r[2]                          # pass(14)

    # Check error conditions.
    # pass(15) (f1 + uint8(128)) is MATLAB-specific (uint8 input) and skipped.
    # (In MATLAB pass(15)/(16) are true whether or not an error is thrown; the
    # intended behaviour is the CHEBFUN:CHEBFUN:plus:matdim error.)
    @test_throws ChebfunError f1 + transpose(g1)                # pass(16)

    # Test addition of array-valued scalar to array-valued chebfun.
    f = chebfun(x -> [sin(x), cos(x), exp(x)], pref)
    g = f + [1 2 3]
    g_exact = xs -> [(1 .+ sin.(xs)) (2 .+ cos.(xs)) (3 .+ exp.(xs))]
    err = feval(g, x) - g_exact(x)
    @test norm(vec(err), Inf) < 10 * maximum(vscale(g) * eps())   # pass(17)

    # Test scalar expansion in chebfun argument.
    f = chebfun(x -> sin(x), pref)
    g = f + [1 2 3]
    g_exact = xs -> [(1 .+ sin.(xs)) (2 .+ sin.(xs)) (3 .+ sin.(xs))]
    err = feval(g, x) - g_exact(x)
    @test isequal(size(g, 2), 3) &&
          norm(vec(err), Inf) < 10 * maximum(vscale(g) * eps())   # pass(18)

    ## QUASIMATRIX

    # Test operation for quasimatrices.
    f2_op = x -> [sin(x) * abs(x - 0.1), exp(x)]
    f2 = chebfun(f2_op, pref)
    f2q = quasimatrix(f2_op, pref)
    r = test_add_function_to_scalar(f2q, vecop(f2_op), alpha, x)
    @test r[1]                          # pass(19)
    @test r[2]                          # pass(20)

    g2_op = x -> [cos(x) * sign(x + 0.2), tan(x)]
    g2 = chebfun(g2_op, pref)
    g2q = quasimatrix(g2_op, pref)
    r = test_add_function_to_function(f2q, vecop(f2_op), g2q, vecop(g2_op), x)
    @test r[1]                          # pass(21)
    @test r[2]                          # pass(22)
    r = test_add_function_to_function(f2, vecop(f2_op), g2q, vecop(g2_op), x)
    @test r[1]                          # pass(23)
    @test r[2]                          # pass(24)
    r = test_add_function_to_function(f2q, vecop(f2_op), g2, vecop(g2_op), x)
    @test r[1]                          # pass(25)
    @test r[2]                          # pass(26)

    # Test addition of array-valued scalar to quasimatrices.
    f = quasimatrix(x -> [sin(x), cos(x), exp(x)], pref)
    g = f + [1 2 3]
    g_exact = xs -> [(1 .+ sin.(xs)) (2 .+ cos.(xs)) (3 .+ exp.(xs))]
    err = feval(g, x) - g_exact(x)
    @test norm(vec(err), Inf) < 10 * maximum(vscale(g) * eps())   # pass(27)

    ## Test on singular function: piecewise smooth chebfun - splitting on.
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]
    # (The tolerance is relative to the largest value at the test points, i.e.
    # to the point closest to the pole at dom[2]; MATLAB's random points reach
    # 6.819, Julia's only 6.699.  At the same points MATLAB and Julia give the
    # same errors (3.80e-13 vs 3.81e-13 at x = 6.4552).  Add a point at
    # dom[2] - 0.2 so that the check does not depend on the random values.)
    x = [x; dom[2] - 0.2]

    pow = -1.0
    op1 = x -> mpower(x - dom[2], pow) * sin(100 * x)    # (MATLAB .^: mpower)
    op2 = x -> mpower(x - dom[2], pow) * cos(300 * x)
    f = chebfun(op1, dom, "exps", [0, pow], "splitting", "on")
    g = chebfun(op2, dom, "exps", [0, pow], "splitting", "on")
    h = f + g
    vals_h = feval(h, x)
    op = x -> mpower(x - dom[2], pow) * (sin(100 * x) + cos(300 * x))
    h_exact = op.(x)
    @test norm(vals_h - h_exact, Inf) < 1e3 * eps() * norm(h_exact, Inf)   # pass(28)

    ## Test for function defined on unbounded domain:

    # Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    opf = x -> exp(-x^2)
    opg = x -> x^2 * exp(-x^2)
    oph = x -> exp(-x^2) + x^2 * exp(-x^2)
    f = chebfun(opf, dom)
    g = chebfun(opg, dom)
    h = f + g
    hVals = feval(h, x)
    hExact = oph.(x)
    err = hVals - hExact
    @test norm(err, Inf) < 1e1 * eps() * get(h, "vscale")      # pass(29)

    ## Test addition between a CHEBFUN and a TRIGFUN.

    dom = [0, pi, 2 * pi]

    # 1. One column case.
    f = chebfun(x -> x + x^2, dom, pref)
    g = chebfun(x -> cos(x), [dom[1], dom[end]], "periodic")
    h1 = f + g
    # We want the result to use the same tech as the one used by f.
    @test get(h1.funs[1].onefun, "tech") === get(f.funs[1].onefun, "tech")   # pass(30)
    h2 = chebfun(x -> x + x^2 + cos(x), dom, pref)
    err = norm(h1 - h2, Inf)
    tol = 10 * eps() * get(h2, "vscale")
    @test err < tol                                             # pass(31)

    # 2. Quasimatrix case.
    f = chebfun(x -> [cos(x), sin(x)], [dom[1], dom[end]], "periodic")
    g = chebfun(x -> [x, x^3], dom, pref)
    h1 = f + g
    # We want the result to use the same tech as the one used by g.
    @test get(extractColumns(h1, 1).funs[1].onefun, "tech") ===
          get(extractColumns(g, 1).funs[1].onefun, "tech")       # pass(32)
    @test get(extractColumns(h1, 2).funs[1].onefun, "tech") ===
          get(extractColumns(g, 2).funs[1].onefun, "tech")       # pass(33)
    h2 = chebfun(x -> [x + cos(x), x^3 + sin(x)], dom, pref)
    @test norm(h1 - h2, Inf) < 1e2 * eps() * get(h2, "vscale")  # pass(34)
end

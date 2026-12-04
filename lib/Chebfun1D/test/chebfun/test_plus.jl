# Port of tests/chebfun/test_plus.m
# (MATLAB's vectorised handles f_op(x) are scalar Julia functions; the exact
# values on the test points are built with `opvals`.  MATLAB norm(A, inf) of a
# matrix is the max row sum: mnorm.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: quasimatrix
using ChebfunCore: extractColumns, mpower, mnorm

@testset "chebfun/plus" begin
    # MATLAB rand(100, 1) after seedRNG(6178) (used by pass(28)).
    MATLAB_RAND_6178 = [
        0.64354474641712045, 0.42100588034220887, 0.13268553691753204, 0.6642418642671637,
        0.52705115008193038, 0.50330480166017633, 0.29538799411276839, 0.25901997892562811,
        0.24447482673324195, 0.95514633969639884, 0.066274177915399357, 0.01706899050849886,
        0.14037896433780983, 0.0047502696323256099, 0.94382452213855161, 0.87274978230126476,
        0.96220362879970223, 0.1041408518088166, 0.13577979093373949, 0.54869040228632115,
        0.60252542469361148, 0.76160929907828201, 0.40449664726098045, 0.11792816545725993,
        0.92800356194174816, 0.54767559842308566, 0.20196330675311835, 0.92323127844231057,
        0.6075766330343183, 0.2408442835264063, 0.87258319619361213, 0.59151795555885245,
        0.55064426289486257, 0.095826529627950241, 0.041645144853716398, 0.38675505107724817,
        0.19373286345634488, 0.76757761310442763, 0.82065608398849532, 0.061103414259733535,
        0.68650809609584873, 0.73422389806616006, 0.63704697342441097, 0.35354488273986107,
        0.25456366487058446, 0.58554958636483956, 0.69962727886752396, 0.38092574070674268,
        0.51809661631639481, 0.49568246030997842, 0.00012991576886745015, 0.42159291063600601,
        0.23248857980698068, 0.66235210860790683, 0.42984718143930001, 0.74138691153837499,
        0.94739957586953916, 0.93706328296099706, 0.76640589175829843, 0.67420750498995052,
        0.40412506703479723, 0.018482581834557199, 0.23110493104839624, 0.092440556435441801,
        0.038186028756032275, 0.11009320359993124, 0.037813685751513781, 0.88402557146942617,
        0.95591944768439008, 0.45747076322082114, 0.44790594949483697, 0.87985256573755344,
        0.63592354942107032, 0.05210501164098913, 0.63367767503259098, 0.26771869338833487,
        0.26357917718613166, 0.90562756452015369, 0.89699506608146184, 0.87885366180113278,
        0.49467293299615278, 0.46777351489864094, 0.9798974516055442, 0.78435147430188645,
        0.55122613355951322, 0.21031324785582994, 0.16632471007816352, 0.96017965409695538,
        0.16358087478634054, 0.69243385989793371, 0.87106162734644121, 0.097223545270781697,
        0.048412349603407567, 0.075498594811115094, 0.29296988168763882, 0.97834539441685808,
        0.78452007369123178, 0.95951374373066556, 0.46869039280653335, 0.45689511708557251,
    ]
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
    # This check depends on the random points: the tolerance is relative to
    # the largest value at the points (closest to the pole at dom[2]); MATLAB
    # and Julia give the same errors at the same points (3.80e-13 vs 3.81e-13
    # at x = 6.4552, 8.87e-13 vs 8.89e-13 > tol at x = 6.8), and MATLAB's test
    # passes with its seedRNG(6178) points, so these exact points (MATLAB's
    # rand(100, 1) after seedRNG(6178)) are used here.
    x = (dom[2] - dom[1]) .* MATLAB_RAND_6178 .+ dom[1]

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

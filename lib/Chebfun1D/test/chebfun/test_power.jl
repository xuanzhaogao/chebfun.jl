# Port of tests/chebfun/test_power.m
# (The MATLAB file defines its own local `normest(f, dom)`: the inf-norm of f
# at random points.  It is `normest_rand` here.  Negative bases with
# non-integer powers in the exact values use mpower.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: quasimatrix
using ChebfunCore: mpower, mnorm

@testset "chebfun/power" begin
    # MATLAB rand(100, 1) after seedRNG(6178) (used by pass(31)).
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

    function normest_rand(f, dom = nothing)
        Random.seed!(6178)
        local xs
        if dom === nothing
            xs = 2 .* rand(100) .- 1
        else
            # (MATLAB: sum(dom)*rand(10,1) - dom(1), which can give points
            # outside dom (where the chebfuns are extrapolated); with MATLAB's
            # seedRNG(6178) all ten points happen to lie in dom.  Sample dom.)
            xs = (dom[2] - dom[1]) .* rand(10) .+ dom[1]
        end
        return mnorm(feval(f, xs), Inf)
    end

    ## Scalar-valued
    f = chebfun(x -> sin(x))
    g = f .^ 0
    @test normest_rand(g - 1) < 10 * eps()                      # pass(1)

    g = f .^ 1
    @test normest_rand(g - f) < 10 * eps()                      # pass(2)

    g = f .^ 2
    h = chebfun(x -> sin(x)^2)
    @test normest_rand(g - h) < 10 * eps()                      # pass(3)

    g = f .^ 3
    h = chebfun(x -> sin(x)^3)
    @test normest_rand(g - h) < 10 * eps()                      # pass(4)

    ## Array-valued
    f = chebfun(x -> [sin(x), cos(x), im * exp(x)])
    fq = quasimatrix(f)

    g = f .^ 0
    @test minimum(size(g)) == 3 && normest_rand(g - 1) < eps()  # pass(5)
    gq = fq .^ 0
    @test normest_rand(gq - g) < eps() * vscale(g)              # pass(6)

    g = f .^ 1
    @test minimum(size(g)) == 3 && normest_rand(g - f) < eps()  # pass(7)
    gq = fq .^ 1
    @test normest_rand(gq - g) < eps() * vscale(g)              # pass(8)

    g = f .^ 2
    h = chebfun(x -> [sin(x)^2, cos(x)^2, -exp(2 * x)])
    @test minimum(size(g)) == 3 && normest_rand(g - h) < 10 * vscale(h) * eps()   # pass(9)
    gq = fq .^ 2
    @test normest_rand(gq - g) < 10 * eps()                     # pass(10)

    g = f .^ 3
    h = chebfun(x -> [sin(x)^3, cos(x)^3, -im * exp(3 * x)])
    @test minimum(size(g)) == 3 && normest_rand(g - h) < 10 * vscale(h) * eps()   # pass(11)
    gq = fq .^ 3
    @test normest_rand(gq - g) < eps() * vscale(g)              # pass(12)

    ## constant .^ CHEBFUN
    f = chebfun(x -> sin(x))
    g = 1 .^ f
    @test normest_rand(g - 1) < 10 * eps()                      # pass(13)

    f = chebfun(x -> sin(x))
    g = (2im) .^ f
    h = chebfun(x -> (2im)^sin(x))
    @test normest_rand(g - h) < 10 * eps()                      # pass(14)

    f = chebfun(x -> [sin(x), cos(x), im * exp(x)])
    fq = quasimatrix(f)
    g = 1 .^ f
    @test minimum(size(g)) == 3 && normest_rand(g - 1) < 10 * eps()   # pass(15)
    gq = 1 .^ fq
    @test normest_rand(gq - g) < 10 * eps() * vscale(h)         # pass(16)

    g = (2im) .^ f
    h = chebfun(x -> [(2im)^sin(x), (2im)^cos(x), (2im)^(im * exp(x))])
    @test minimum(size(g)) == 3 && normest_rand(g - h) < 100 * eps()  # pass(17)
    gq = (2im) .^ fq
    @test normest_rand(gq - g) < 10 * eps() * vscale(h)         # pass(18)

    ## CHEBFUN .^ CHEBFUN

    x = chebfun(x -> x, [0.1, 2])
    g = x .^ x
    h = chebfun(x -> mpower(x, x), [0.1, 2])      # (MATLAB x.^x: mpower)
    @test normest_rand(g - h, [0.1, 2]) < 10 * eps() * vscale(h)   # pass(19)

    x = chebfun(x -> [x, exp(im * x)], [0.1, 2])
    g = x .^ x
    h = chebfun(x -> [mpower(x, x), mpower(exp(im * x), exp(im * x))], [0.1, 2])
    @test normest_rand(g - h, [0.1, 2]) < 10 * eps() * vscale(h)   # pass(20)

    xq = quasimatrix(x)
    gq = xq .^ xq
    @test normest_rand(g - gq, [0.1, 2]) < 10 * eps() * vscale(h)  # pass(21)

    ######################### singular function: ##########################
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values:
    Random.seed!(6178)
    domCheck = [dom[1] + 0.1, dom[2] - 0.1]
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    ## SINGFUN .^ 2:
    pow = -1.5
    b = 2
    op = x -> (x - dom[1])^pow
    opExact = x -> (x - dom[1])^(b * pow)

    f = chebfun(op, dom, "exps", [pow, 0])
    g = f .^ b
    vals_g = feval(g, x)

    vals_exact = opExact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)   # pass(22)

    ## SINGFUN .^ constant integer:
    pow = -0.5
    b = 3
    op = x -> sin(100 * x) * (x - dom[1])^pow
    opExact = x -> sin(100 * x)^b * (x - dom[1])^(b * pow)

    f = chebfun(op, dom, "exps", [pow, 0], "splitting", "on")
    g = f .^ b
    vals_g = feval(g, x)

    vals_exact = opExact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)   # pass(23)

    ## Square root via POWER - A positive piece-wise example with singularities:
    pow = -1.5
    op = x -> (sin(100 * x)^2 + 1) * (x - dom[1])^pow
    opExact = x -> sqrt(sin(100 * x)^2 + 1) * (x - dom[1])^(pow / 2)

    f = chebfun(op, dom, "exps", [pow, 0], "splitting", "on")
    g = f .^ (1 / 2)
    vals_g = feval(g, x)

    vals_exact = opExact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)   # pass(24)

    ## General power - A smooth function - the Runge function and positive power:
    # Define a domain:
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values:
    Random.seed!(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    op = x -> 1 / (1 + 25 * x^2)
    b = 0.6
    opExact = x -> 1 / ((1 + 25 * x^2)^b)

    f = chebfun(op, dom, "splitting", "on")
    g = f .^ b
    vals_g = feval(g, x)

    vals_exact = opExact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e1 * eps() * norm(vals_exact, Inf)   # pass(25)

    ## General power - A smooth function - the Runge function and negative power:
    op = x -> 1 / (1 + 25 * x^2)
    b = -1.6
    opExact = x -> 1 / ((1 + 25 * x^2)^b)

    f = chebfun(op, dom, "splitting", "on")
    g = f .^ b
    vals_g = feval(g, x)

    vals_exact = opExact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)   # pass(26)

    ## General power - A smooth function - a real function with varying sign and
    # positive power:
    op = x -> sin(10 * x)
    b = 0.8
    opExact = xs -> mpower(sin.(10 .* xs), b)

    f = chebfun(op, dom, "splitting", "on")
    g = f .^ b
    vals_g = feval(g, x)

    vals_exact = opExact(x)
    err = norm(vals_g - vals_exact, Inf)
    tol = 1e4 * eps() * norm(vals_exact, Inf)
    @test err < tol                                             # pass(27)

    ## General power - A smooth function - a real function with varying sign and
    # negative power:
    op = x -> sin(10 * x)
    b = -0.65
    opExact = xs -> mpower(sin.(10 .* xs), b)

    f = chebfun(op, dom, "splitting", "on")
    g = f .^ b
    vals_g = feval(g, x)

    vals_exact = opExact(x)
    err = norm(vals_g - vals_exact, Inf)
    tol = 1e4 * eps() * norm(vals_exact, Inf)
    @test err < 2 * tol                                         # pass(28)

    ## General power - A smooth function - a complex function and positive power:
    op = x -> sin(3 * x) + im * cos(2 * x)
    b = 1.7
    opExact = x -> (sin(3 * x) + im * cos(2 * x))^b

    f = chebfun(op, dom, "splitting", "on")
    g = f .^ b
    vals_g = feval(g, x)

    vals_exact = opExact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)   # pass(29)

    ## General power - A smooth function - a complex function and negative power:
    op = x -> sin(3 * x) + im * cos(2 * x)
    b = -0.77
    opExact = x -> (sin(3 * x) + im * cos(2 * x))^b

    f = chebfun(op, dom, "splitting", "on")
    g = f .^ b
    vals_g = feval(g, x)

    vals_exact = opExact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)   # pass(30)

    ## General power - A singular function - a positive function and positive power:
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values:
    Random.seed!(6178)
    domCheck = [dom[1] + 0.1, dom[2] - 0.1]
    # This check depends on the random points: the tolerance is relative to
    # the largest value at the points, near the singularity at dom[1], and
    # the error near the singularity is a few ulps in MATLAB as in Julia (at
    # the same points both give the same errors, e.g. 3.375e-14 > tol at
    # x = -1.9).  MATLAB's test passes with its seedRNG(6178) points, so these
    # exact points (MATLAB's rand(100, 1) after seedRNG(6178)) are used here.
    x = (domCheck[2] - domCheck[1]) .* MATLAB_RAND_6178 .+ domCheck[1]

    b = 0.77
    op = x -> mpower(x - dom[1], -1.2)       # (MATLAB .^: mpower)
    opExact = x -> mpower(x - dom[1], -1.2 * b)

    f = chebfun(op, dom, "splitting", "on", "exps", [-1.2, 0])
    g = f .^ b
    vals_g = feval(g, x)

    vals_exact = opExact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e1 * eps() * norm(vals_exact, Inf)   # pass(31)

    ## General power - A smooth function with varying sign and positive power:
    b = 0.77
    op = x -> sin(20 * x) * mpower(x - dom[1], -1.2)
    opExact = xs -> mpower(sin.(20 .* xs), b) .* (xs .- dom[1]) .^ (-1.2 * b)

    f = chebfun(op, dom, "splitting", "on", "exps", [-1.2, 0])
    g = f .^ b
    vals_g = feval(g, x)

    vals_exact = opExact(x)
    err = norm(vals_g - vals_exact, Inf)
    tol = 1e3 * eps() * norm(vals_exact, Inf)
    @test err < tol                                             # pass(32)

    ## General power - A smooth function with varying sign and positive power:
    b = 0.69
    op = x -> (sin(20 * x) + im * cos(3 * x)) * mpower(x - dom[1], -1.2) * mpower(dom[2] - x, -0.49)
    opExact = x -> ((sin(20 * x) + im * cos(3 * x))^b) * ((x - dom[1])^(-1.2 * b)) *
                   ((dom[2] - x)^(-0.49 * b))

    f = chebfun(op, dom, "splitting", "on", "exps", [-1.2, -0.49])
    g = f .^ b
    vals_g = feval(g, x)

    vals_exact = opExact.(x)
    err = norm(vals_g - vals_exact, Inf)
    tol = 1e3 * eps() * norm(vals_exact, Inf)
    @test err < tol                                             # pass(33)

    ####################### function on unbounded domain: ######################

    ## Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # General power of a function converging to constant values at -Inf and Inf:
    op = x -> x^2 * exp(-x^2) + 2
    pow = 0.6
    opg = x -> (x^2 * exp(-x^2) + 2)^pow
    f = chebfun(op, dom)
    g = power(f, pow)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e2 * eps() * vscale(g)              # pass(34)

    # Blow-up function and general power:
    op = x -> x^2 * (1 - exp(-x^2)) + 2
    pow = 1.5
    opg = x -> (x^2 * (1 - exp(-x^2)) + 2)^pow
    f = chebfun(op, dom, "exps", [2, 2])
    g = power(f, pow)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e7 * eps() * vscale(g)              # pass(35)

    ## Functions on [a inf]:

    # Set the domain:
    dom = [1, Inf]
    domCheck = [1, 1e2]

    # Generate a few random points to use as test values.  MATLAB's draws
    # (rand(100,1) continuing the seedRNG(6178) stream) are used: pass(37)'s
    # error depends on the sample points (MATLAB's own error is 4.36e-13 at
    # these points, tolerance 9.07e-13; Julia gives the same 4.3630745717726516e-13).
    x = [
        5.603974347223007, 34.006157750462464, 27.497177608682847, 79.85408998799012,
        39.46726230243162, 2.1322796133882522, 67.58251803967327, 20.254033570292865,
        54.00346345648581, 82.27325949990028, 97.81581395007251, 9.405036998052172,
        80.85263058925456, 85.89712160119062, 64.50146624997188, 52.52581584443434,
        8.55210028030376, 48.924489282583124, 35.83382720102071, 22.27729207355873,
        87.67130122264767, 28.842596075916468, 67.55991456744353, 24.437973187212798,
        41.30495075269007, 82.52297281741852, 65.47114934410628, 37.778068991332404,
        95.49835314737135, 61.23090956967061, 36.63309560354714, 96.1298831508724,
        36.642101072815365, 6.332464492698332, 62.52741984604206, 2.745211021807637,
        27.351845866032505, 8.089183616664151, 47.01346307672337, 10.011206365259845,
        42.66391083151464, 73.4077306210167, 46.8407813735074, 99.8202083715576,
        55.46156438007347, 50.35663536631727, 85.18676894560977, 99.78858642906084,
        69.29343788141865, 89.1980837244807, 46.27177231250549, 34.97860264383464,
        97.73658644577587, 44.46562547479201, 20.52962626269801, 72.4313321856442,
        37.209196477718606, 47.0466637372761, 4.747816692898717, 72.31018897269793,
        77.83862100621774, 67.5959345915086, 95.01898521087325, 2.0930040976602204,
        12.686212963522488, 24.876050385251027, 71.80032924188313, 73.80776968324754,
        98.19627430836374, 29.993819168315852, 46.27979419612679, 93.17630524081234,
        8.094560702872247, 54.429749587895124, 52.33584532787045, 10.841777353055072,
        83.02863028462262, 28.978857263192385, 55.867902132994196, 77.6385901235181,
        85.91950809357775, 35.614346149690114, 14.10489112055234, 85.70099108018498,
        57.157150714572055, 66.95291757465898, 31.78489960924419, 70.9529525383092,
        18.567848500896947, 79.0062412758241, 57.48046630880417, 77.70603377374992,
        27.3311006145662, 62.01771826865703, 86.81864682265626, 40.51558298536595,
        26.41441279776157, 19.974927522473738, 80.44122980000026, 76.32145441823673,
    ]

    # Integer power of a function converging to a constant at Inf:
    op = x -> x * exp(-x) + 3
    pow = 2
    opg = x -> (x * exp(-x) + 3)^pow
    f = chebfun(op, dom)
    g = power(f, pow)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e1 * eps() * vscale(g)              # pass(36)

    # Oscillatory function with varying sign and integer power:
    op = x -> 0.1 + sin(10 * x) / exp(x)
    pow = 3
    opg = x -> (0.1 + sin(10 * x) / exp(x))^pow
    f = chebfun(op, dom, "splitting", "on")
    g = power(f, pow)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e5 * eps() * vscale(g)              # pass(37)

    # Blow-up function and negative integer power:
    op = x -> x * (5 + exp(-x^3))
    pow = -3
    opg = x -> (x * (5 + exp(-x^3)))^pow
    f = chebfun(op, dom, "exps", [0, 1])
    g = power(f, pow)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e2 * eps() * vscale(g)              # pass(38)

    ## Test an array-valued CHEBFUN --> quasimatrix.
    x = chebfun(x -> x, [-1, 1.5])     # (MATLAB: chebfun('x', [-1 1.5]))
    # MATLAB: xx = sort(2*rand(100)-1), a 100 x 100 matrix sorted column-wise.
    xx = sort(2 .* rand(100, 100) .- 1; dims = 1)
    pow = [-0.1 0.3]        # API?: power(f, row of powers) as a 1 x 2 Matrix
    opExact = xs -> [mpower(xs, pow[1]) mpower(xs .+ 0.5, pow[2])]
    f = [x (x + 0.5)]
    g = power(f, pow)
    # MATLAB evaluates g at the matrix xx (a 100 x 200 result) and takes the
    # matrix inf-norm (max row sum); the row sums do not depend on the column
    # order, so the columns of xx are evaluated one at a time here.
    G = reduce(hcat, [feval(g, xx[:, j]) for j in axes(xx, 2)])
    E = reduce(hcat, [opExact(xx[:, j]) for j in axes(xx, 2)])
    err = mnorm(G - E, Inf)
    tol = 1e4 * maximum(eps() * vscale(g))
    @test err < tol                                             # pass(39)

    ## Test single CHEBFUN raised to an array of non-negative integer powers:
    x = chebfun(x -> x)     # (MATLAB: chebfun('x'))
    f = x .^ [0 1 2 3 4 5]  # (MATLAB: x.^(0:5), a row of powers)
    g = chebfun(x -> x .^ (0:5))
    @test norm(f - g, Inf) < tol                                # pass(40)

    pows = [-2 -0.5 1.25 3]
    f = (1 + x .^ 2) .^ pows
    g = chebfun(x -> (1 + x^2) .^ vec(pows))
    @test norm(f - g, Inf) < tol                                # pass(41)
end

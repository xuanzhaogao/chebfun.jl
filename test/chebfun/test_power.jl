# Port of tests/chebfun/test_power.m
# (The MATLAB file defines its own local `normest(f, dom)`: the inf-norm of f
# at random points.  It is `normest_rand` here.  Negative bases with
# non-integer powers in the exact values use mpower.)
using Chebfun, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun: quasimatrix, mpower, mnorm

@testset "chebfun/power" begin

    # MATLAB sin(+-Inf) = NaN (Julia's sin throws a DomainError); the
    # constructor samples ops at +-Inf on unbounded domains.
    sinInf(x) = isinf(x) ? NaN : sin(x)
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
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]
    # (The tolerance is relative to the largest value at the test points, near
    # the singularity at dom[1]; MATLAB's random points come within 0.002 of
    # domCheck[1], Julia's do not.  Include domCheck[1] so that the check does
    # not depend on the random values: at the same points MATLAB and Julia
    # give the same errors.)
    x = [domCheck[1]; x]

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

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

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
    op = x -> 0.1 + sinInf(10 * x) / exp(x)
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

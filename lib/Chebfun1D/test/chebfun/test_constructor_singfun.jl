# Port of tests/chebfun/test_constructor_singfun.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random

@testset "chebfun/constructor_singfun" begin
    pref = chebfunpref()

    ## Specify the singularity by passing the exact exponents to preferences:
    # No singularity detection involved:

    # define the domain:
    dom = [-2, 7]

    # Generate a few random points to use as test values:
    seedRNG(6178)
    x = diff(dom)[1] .* rand(100) .+ dom[1]

    # create function handle:
    pow = -0.5
    op = x -> (x - dom[1])^pow * sin(x)

    # construction:
    f = chebfun(op, dom, "exps", [pow 0])

    # check values:
    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval .- vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)

    ## Specify the singularity using Chebfun v4 syntax:
    # No singularity detection involved:

    # define the domain:
    dom = [-2, 7]

    # Generate a few random points to use as test values:
    seedRNG(6178)
    x = diff(dom)[1] .* rand(100) .+ dom[1]

    # create function handle:
    pow = -0.5
    op = x -> (x - dom[1])^pow * sin(x)

    # construction:
    f = chebfun(op, dom, "exps", [pow 0])

    # check values:
    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval .- vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)

    ## Specify the singularity by specifying the type of singularities to
    ## preferences:
    # Singularity detection is involved:

    # define the domain:
    dom = [-1, 1]

    # Generate a few random points to use as test values:
    seedRNG(6178)
    x = diff(dom)[1] .* rand(100) .+ dom[1]

    # create function handle:
    pow = -0.5
    op = x -> (x - dom[1])^pow * sin(x)

    # construction:
    f = chebfun(op, dom, "blowup", 2, "singType", ["sing", "none"])

    # check values:
    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval .- vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)

    ## Specify the singularity types using Chebfun v4 syntax:
    # Singularity detection is involved:

    # define the domain:
    dom = [-1, 1]

    # Generate a few random points to use as test values:
    seedRNG(6178)
    x = diff(dom)[1] .* rand(100) .+ dom[1]

    # create function handle:
    pow = -0.5
    op = x -> (x - dom[1])^pow * sin(x)

    # construction:
    f = chebfun(op, dom, "blowup", 2)

    # check values:
    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval .- vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)

    # Same thing but using 'blowup' and flag '2' instead:
    f = chebfun(op, dom, "blowup", 2)
    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval .- vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)

    ## Specify the singularity by naming the type of singularities to
    ## preferences:
    # Singularity detection is involved:

    # define the domain:
    dom = [-1, 1]

    # Generate a few random points to use as test values:
    seedRNG(6178)
    x = diff(dom)[1] .* rand(100) .+ dom[1]

    # create function handle:
    pow = -1.0
    op = x -> (x - dom[1])^pow * sin(x)

    # construction:
    f = chebfun(op, dom, "blowup", 2, "singType", ["pole", "none"])

    # check values:
    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval .- vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)

    ## Specify the singularity types using Chebfun v4 syntax:
    # Singularity detection is involved:

    # define the domain:
    dom = [-1, 1]

    # Generate a few random points to use as test values:
    seedRNG(6178)
    x = diff(dom)[1] .* rand(100) .+ dom[1]

    # create function handle:
    pow = -2.0
    op = x -> (x - dom[1])^pow * sin(x)

    # construction:
    f = chebfun(op, dom, "blowup", 1)

    # check values:
    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval .- vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)

    ##########################################################################

    ##
    # Test for default domain without specifying domain in chebfun constructor
    # calling sequence:

    ## specify the singularity by specifying the type of singularities to
    ## preferences:
    # Singularity detection is involved:

    # define the domain:
    dom = [-1, 1]

    # Generate a few random points to use as test values:
    seedRNG(6178)
    x = diff(dom)[1] .* rand(100) .+ dom[1]

    # create function handle:
    pow = -0.5
    op = x -> (x - dom[1])^pow * sin(x)

    # construction:
    f = chebfun(op, "blowup", 2, "singType", ["sing", "none"])

    # check values:
    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval .- vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)

    ## Specify the singularity types using Chebfun v4 syntax:
    # Singularity detection is involved:

    # define the domain:
    dom = [-1, 1]

    # Generate a few random points to use as test values:
    seedRNG(6178)
    x = diff(dom)[1] .* rand(100) .+ dom[1]

    # create function handle:
    pow = -0.5
    op = x -> (x - dom[1])^pow * sin(x)

    # construction:
    f = chebfun(op, "blowup", 2)

    # check values:
    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval .- vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)

    ## Specify the singularity by specifying the type of singularities to
    ## preferences:
    # Singularity detection is involved:

    # define the domain:
    dom = [-1, 1]

    # Generate a few random points to use as test values:
    seedRNG(6178)
    x = diff(dom)[1] .* rand(100) .+ dom[1]

    # create function handle:
    pow = -1.0
    op = x -> (x - dom[1])^pow * sin(x)

    # construction:
    f = chebfun(op, "blowup", 2, "singType", ["pole", "none"])

    # check values:
    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval .- vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)

    ## Specify the singularity types using Chebfun v4 syntax:
    # Singularity detection is involved:

    # define the domain:
    dom = [-1, 1]

    # Generate a few random points to use as test values:
    seedRNG(6178)
    x = diff(dom)[1] .* rand(100) .+ dom[1]

    # create function handle:
    pow = -2.0
    op = x -> (x - dom[1])^pow * sin(x)

    # construction:
    f = chebfun(op, "blowup", 1)

    # check values:
    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval .- vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)

    ## Piecewise smooth chebfun: a mix of functions with finite and infinite
    ## values.
    # define the domain:
    dom = [-2, -1, 0, 1]

    op1 = x -> sin(x)
    op2 = x -> 1 / (1 + x)
    op3 = x -> x + 1
    ops = [op1, op2, op3]
    f = chebfun(ops, dom, "exps", [0 0 -1 0 0 0])

    # check values:
    result = falses(3)
    for j in 1:3
        # define the domain:
        curDom = dom[j:j+1]

        # Generate a few random points to use as test values:
        x = diff(curDom)[1] .* rand(100) .+ curDom[1]

        fval = feval(f, x)
        vals_exact = ops[j].(x)
        err = fval .- vals_exact
        result[j] = norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)
    end

    @test all(result)

    ## Piecewise smooth chebfun: splitting on.

    # define the domain:
    dom = [-2, 3]

    op = x -> sin(300 * x) / ((x - dom[1]) * (x - dom[2]))
    f = chebfun(op, dom, "exps", [-1 -1], "splitting", "on")

    # check values:

    # Generate a few random points to use as test values:
    x = diff(dom)[1] .* rand(100) .+ dom[1]

    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval .- vals_exact
    @test norm(err, Inf) < 1e4 * eps() * norm(vals_exact, Inf)

    ## Multipole subdomains with blowup flag set 1:

    # Set the domain:
    dom = [-2, 0, 7]
    op1 = x -> sin(x) / ((x - dom[1]) * (dom[2] - x))
    op2 = x -> cos(x) / ((x - dom[2])^2 * (dom[3] - x))
    ops = [op1, op2]
    f = chebfun(ops, dom, "blowup", 1)

    # check values:

    # Generate a few random points to use as test values:
    x1 = diff(dom[1:2])[1] .* rand(100) .+ dom[1]
    x2 = diff(dom[2:3])[1] .* rand(100) .+ dom[2]

    fval1 = feval(f, x1)
    vals_exact1 = op1.(x1)
    err1 = fval1 .- vals_exact1
    fval2 = feval(f, x2)
    vals_exact2 = op2.(x2)
    err2 = fval2 .- vals_exact2

    @test norm([err1; err2], Inf) < 1e2 * eps() * norm([vals_exact1; vals_exact2], Inf)

    # Exponents is set to NaN:
    op = x -> exp(x) * sqrt(1 + x) / (1 - x)^2
    f = chebfun(op, "exps", [0.5 NaN])
    x = 2 .* rand(100) .- 1
    fx = feval(f, x)
    f_exact = op.(x)
    err = fx .- f_exact
    @test norm(err, Inf) < 1e1 * eps() * norm(f_exact, Inf)

    ## See #1486

    # (norm of a chebfun is owned by the calculus group.)
    @testset "norm" begin
        f = chebfun(x -> tan(x), [0, pi], "splitting", "on", "blowup", "on")
        @test norm(f, Inf) > 0
    end
    f = chebfun(x -> tan(x), [5 * pi, 6 * pi], "splitting", "on", "blowup", 1)
    @test length(f.domain) == 3
end

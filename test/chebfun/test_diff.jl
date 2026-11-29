# Port of tests/chebfun/test_diff.m
using Chebfun, Test, LinearAlgebra, Random

@testset "chebfun/diff" begin
    pref = chebfunpref()

    # Generate a few random points in [-1 1] to use as test values.
    seedRNG(7681)
    xr = 2 .* rand(1000) .- 1

    # Check empty case.
    @test isempty(diff(chebfun()))

    # Check an example with breakpoints:
    f1 = chebfun(sin, [-1, -0.5, 0.5, 1], pref)
    df1 = diff(f1)
    df1_exact = cos
    @test norm(feval(df1, xr) - df1_exact.(xr), Inf) < 100 * vscale(df1) * eps()

    # Check behavior for row chebfuns.
    # needs struct: transpose
    @test_broken begin
        f1t = transpose(f1)
        df1t = diff(f1t, 1, 2)
        norm(feval(df1t, xr) - permutedims(cos.(xr)), Inf) < 100 * vscale(df1t) * eps()
    end

    ## Check behavior for array-valued chebfuns.
    f3 = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0.5, 1], pref)
    df3 = diff(f3)
    df3_exact = x -> [cos.(x) -sin.(x) exp.(x)]
    # needs struct: scalar vscale(f) of an array-valued chebfun
    @test_broken maximum(abs.(feval(df3, xr) - df3_exact(xr))) < 1e3 * vscale(df3) * eps()

    ## Check N argument.
    d2f1 = diff(f1, 2)
    d2f1_exact = x -> -sin(x)
    @test norm(feval(d2f1, xr) - d2f1_exact.(xr), Inf) < 1e4 * vscale(d2f1) * eps()

    d2f3 = diff(f3, 2)
    d2f3_exact = x -> [-sin.(x) -cos.(x) exp.(x)]
    # needs struct: scalar vscale
    @test_broken maximum(abs.(feval(d2f3, xr) - d2f3_exact(xr))) < 1e5 * vscale(d2f3) * eps()

    # Check dim argument.
    df3_col = diff(f3, 1, 2)
    df3_col_exact = x -> [(cos.(x) - sin.(x)) (exp.(x) - cos.(x))]
    # needs struct: scalar vscale
    @test_broken maximum(abs.(feval(df3_col, xr) - df3_col_exact(xr))) < 10 * vscale(df3_col) * eps()

    # needs struct: transpose, scalar vscale
    @test_broken begin
        df3t_row = diff(transpose(f3), 1, 1)
        maximum(abs.(feval(df3t_row, xr) - permutedims(df3_col_exact(xr)))) <
            10 * vscale(df3t_row) * eps()
    end

    # Check error conditions.
    err = try
        diff(f3, 1, 3); nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:diff:dim"

    ## Test on singular function: splitting on.
    dom = [-2, 7]
    domCheck = [dom[1] + 0.1, dom[2] - 0.1]

    # Generate a few random points to use as test values.
    seedRNG(6178)
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    pow = -0.5
    op = x -> (x - dom[1])^pow * sin(200 * x)
    # needs core: splitting
    @test_broken begin
        f = chebfun(op, dom, "exps", [pow, 0], "splitting", "on")
        df = diff(f)
        vals_df = feval(df, x)
        df_exact = x -> (x - dom[1])^(pow - 1) * (pow * sin(200 * x) + 200 * (x - dom[1]) * cos(200 * x))
        vals_exact = df_exact.(x)
        err = vals_df - vals_exact
        norm(err, Inf) < 1e6 * eps() * norm(vals_exact, Inf)
    end

    ## Test on function defined on unbounded domain:
    dom = [-Inf, Inf]
    domCheck = [-1e2, 1e2]
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    op = x -> (1 - exp(-x^2)) / x
    # needs core: splitting; get(::ChebFun, "vscale")
    @test_broken begin
        f = chebfun(op, dom, "splitting", "on")
        g = diff(f)
        op_g = x -> 2 * exp(-x^2) + (exp(-x^2) - 1) / x^2
        gVals = feval(g, x)
        gExact = op_g.(x)
        err = gVals - gExact
        norm(err, Inf) < 1e3 * eps() * get(g, "vscale")
    end
end

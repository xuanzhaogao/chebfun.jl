# Port of tests/bndfun/test_diff.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: MStruct, feval, mpower
using Base: get

@testset "bndfun/diff" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    # Set the domain.
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    # Spot-check derivatives for a couple of functions.

    f = bndfun(x -> exp(x / 10) - x, MStruct(domain = dom), pref)
    df = diff(f)
    df_exact = x -> exp(x / 10) / 10 - 1
    err = df_exact.(x) - feval(df, x)
    @test norm(err, Inf) < 1e3 * vsm(f) * eps()

    f = bndfun(x -> atan(x), MStruct(domain = dom), pref)
    df = diff(f)
    df_exact = x -> 1 / (1 + x^2)
    err = df_exact.(x) - feval(df, x)
    @test norm(err, Inf) < 1e3 * vsm(f) * eps()

    f = bndfun(x -> sin(x), MStruct(domain = dom), pref)
    df = diff(f)
    df_exact = x -> cos(x)
    err = df_exact.(x) - feval(df, x)
    @test norm(err, Inf) < 1e3 * vsm(f) * eps()

    z = exp(2 * pi * im / 3)
    f = bndfun(t -> airyai(z * t), MStruct(domain = dom), pref)
    df = diff(f)
    df_exact = t -> z * airyaiprime(z * t)
    err = df_exact.(x) - feval(df, x)
    @test norm(err, Inf) < 1e3 * vsm(f) * eps()

    # Verify that calling diff() gives the same answer as direct
    # construction.

    f = bndfun(x -> 0.5 * x - 0.0625 * sin(8 * x), MStruct(domain = dom), pref)
    df = bndfun(x -> sin(4 * x)^2, MStruct(domain = dom), pref)
    err = diff(f) - df
    @test vsm(err) < 1e4 * vsm(f) * eps()

    # Verify basic differentiation rules.

    f = bndfun(x -> x * sin(x^2) - 1, MStruct(domain = dom), pref)
    df = diff(f)
    g = bndfun(x -> exp(-x^2), MStruct(domain = dom), pref)
    dg = diff(g)

    tol_f = 10 * vsm(f) * eps()
    tol_df = 10 * vsm(df) * eps()
    tol_g = 10 * vsm(g) * eps()
    tol_dg = 10 * vsm(dg) * eps()

    errfn = diff(f + g) - (df + dg)
    err = feval(errfn, x)
    @test norm(err, Inf) < maximum([tol_f; tol_g; tol_df; tol_dg])

    errfn = diff(f .* g) - (f .* dg + g .* df)
    err = feval(errfn, x)
    @test norm(err, Inf) < 1e1 * maximum([tol_f; tol_g; tol_df; tol_dg])

    con = bndfun(x -> 1.0, MStruct(domain = dom), pref)
    dconst = diff(con)
    err = feval(dconst, x)
    @test norm(err, Inf) <= 10 * vsm(dconst) * eps()

    # Check higher-order derivatives.

    f = bndfun(x -> x * atan(x) - x - 0.5 * log(1 + x^2), MStruct(domain = dom), pref)
    df2 = diff(f, 2)
    df2_exact = x -> 1 / (1 + x^2)
    err = df2_exact.(x) - feval(df2, x)
    @test norm(err, Inf) < 1e7 * vsm(df2)^2 * eps()

    f = bndfun(x -> sin(x), MStruct(domain = dom), pref)
    df4 = diff(f, 4)
    df4_exact = x -> sin(x)
    err = norm(df4_exact.(x) - feval(df4, x), Inf)
    tol = 10 * vsm(df4) * eps()
    @test err < 1e6 * tol

    f = bndfun(x -> x^5 + 3 * x^3 - 2 * x^2 + 4, MStruct(domain = dom), pref)
    df6 = diff(f, 6)
    df6_exact = x -> 0.0
    err = df6_exact.(x) - feval(df6, x)
    @test norm(err, Inf) <= vsm(df6)^6 * eps()

    # Check operation for array-valued bndfun objects.

    f = bndfun(x -> [sin(x), x^2, exp(im * x)], MStruct(domain = dom), pref)
    df_exact = x -> [cos.(x) 2 .* x im .* exp.(im .* x)]
    err = feval(diff(f), x) - df_exact(x)
    @test norm(vec(err), Inf) < 1e3 * vsm(f) * eps()

    # DIM option.
    dim2df = diff(f, 1, 2)
    g = x -> [(x .^ 2 .- sin.(x)) (exp.(im .* x) .- x .^ 2)]
    err = feval(dim2df, x) - g(x)
    @test norm(vec(err), Inf) < 10 * vsm(f) * eps()

    dim2df2 = diff(f, 2, 2)
    g = x -> exp(im * x) - 2 * x^2 + sin(x)
    err = feval(dim2df2, x) - g.(x)
    @test norm(vec(err), Inf) < 10 * vsm(f) * eps()

    # DIM option should return an empty bndfun for non-array-valued input.
    f = bndfun(x -> x^3, MStruct(domain = dom), pref)
    dim2df = diff(f, 1, 2)
    @test isempty(dim2df)

    # Test on singular function:

    pow = -0.5
    op = x -> mpower(x - dom[1], pow) * sin(x)
    pref.blowup = true
    data = MStruct()
    data.domain = dom
    data.exponents = [pow, 0]
    f = bndfun(op, data, pref)
    df = diff(f)
    vals_df = feval(df, x)
    df_exact = x -> mpower(x - dom[1], pow - 1) * (pow * sin(x) + (x - dom[1]) * cos(x))
    vals_exact = df_exact.(x)
    err = vals_df - vals_exact
    @test norm(err, Inf) < 1e5 * eps() * norm(vals_exact, Inf)
end

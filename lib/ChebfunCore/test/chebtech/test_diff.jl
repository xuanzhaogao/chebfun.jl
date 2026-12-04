# Port of tests/chebtech/test_diff.m
using ChebfunCore, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: make, techPref, vscale, feval, mnorm

@testset "chebtech/diff" begin
    pref = techPref(ChebTech2)
    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    for testclass in (ChebTech1, ChebTech2)
        # Spot-check derivatives for a couple of functions.

        f = make(testclass, x -> exp(x) - x, nothing, pref)
        df = diff(f)
        df_exact = x -> exp.(x) .- 1
        err = mnorm(df_exact(x) - feval(df, x), Inf)
        tol = 100 * vscale(df)[1] * eps()
        @test err < tol

        f = make(testclass, x -> atan(x), nothing, pref)
        df = diff(f)
        df_exact = x -> 1 ./ (1 .+ x .^ 2)
        err = mnorm(df_exact(x) - feval(df, x), Inf)
        tol = 500 * vscale(df)[1] * eps()
        @test err < 10 * tol

        f = make(testclass, x -> sin(x), nothing, pref)
        df = diff(f)
        df_exact = x -> cos.(x)
        err = mnorm(df_exact(x) - feval(df, x), Inf)
        tol = 100 * vscale(df)[1] * eps()
        @test err < tol

        z = exp(2 * pi * im / 3)
        f = make(testclass, t -> airyai(z * t), nothing, pref)
        df = diff(f)
        df_exact = t -> z .* airyaiprime.(z .* t)
        err = mnorm(df_exact(x) - feval(df, x), Inf)
        tol = 1e3 * vscale(df)[1] * eps()
        @test err < tol

        # Verify that calling diff() gives the same answer as direct construction.

        f = make(testclass, x -> 0.5 * x - 0.0625 * sin(8 * x), nothing, pref)
        df = make(testclass, x -> sin(4 * x)^2, nothing, pref)
        err = diff(f) - df
        @test mnorm(err.coeffs, Inf) < 100 * vscale(df)[1] * eps()

        # Verify basic differentiation rules.

        f = make(testclass, x -> x * sin(x^2) - 1, nothing, pref)
        df = diff(f)
        g = make(testclass, x -> exp(-x^2), nothing, pref)
        dg = diff(g)
        tol_f = 10 * vscale(df)[1] * eps()
        tol_g = 10 * vscale(dg)[1] * eps()

        errfn = diff(f + g) - (df + dg)
        err = feval(errfn, x)
        @test mnorm(err, Inf) < max(tol_f, tol_g)

        errfn = diff(f .* g) - (f .* dg + g .* df)
        err = feval(errfn, x)
        @test mnorm(err, Inf) < 10 * length(f) * max(tol_f, tol_g)

        cnst = make(testclass, x -> 1.0, nothing, pref)
        dconst = diff(cnst)
        err = feval(dconst, x)
        @test mnorm(err, Inf) == 0

        # Check higher-order derivatives.  (NB:  We relax the tolerance by n + 1
        # factors of 10, where n is the number of derivatives taken.)

        f = make(testclass, x -> x * atan(x) - x - 0.5 * log(1 + x^2), nothing, pref)
        df2 = diff(f, 2)
        df2_exact = x -> 1 ./ (1 .+ x .^ 2)
        err = df2_exact(x) - feval(df2, x)
        @test mnorm(err, Inf) < 1e6 * vscale(df2)[1] * eps()

        f = make(testclass, x -> sin(x), nothing, pref)
        df4 = diff(f, 4)
        df4_exact = x -> sin.(x)
        err = mnorm(df4_exact(x) - feval(df4, x), Inf)
        tol = 1e7 * vscale(df4)[1] * eps()
        @test err < tol

        f = make(testclass, x -> x^5 + 3 * x^3 - 2 * x^2 + 4, nothing, pref)
        df6 = diff(f, 6)
        df6_exact = x -> zeros(size(x))
        err = df6_exact(x) - feval(df6, x)
        tol = 900 * vscale(df4)[1] * eps()
        @test mnorm(err, Inf) == 0

        # Check operation for array-valued chebtech objects.

        f = make(testclass, x -> [sin(x), x^2, exp(im * x)], nothing, pref)
        df = diff(f)
        df_exact = x -> [cos.(x) 2 .* x im .* exp.(im .* x)]
        err = feval(df, x) - df_exact(x)
        @test mnorm(vec(err), Inf) < 1e2 * maximum(vscale(df) * eps())

        # DIM option.
        dim2df = diff(f, 1, 2)
        g = x -> [(x .^ 2 .- sin.(x)) (exp.(im .* x) .- x .^ 2)]
        err = feval(dim2df, x) - g(x)
        @test size(vscale(dim2df)) == (1, 2) &&
              (mnorm(vec(err), Inf) < 10 * maximum(vscale(dim2df) * eps()))

        dim2df2 = diff(f, 2, 2)
        g = x -> exp.(im .* x) .- 2 .* x .^ 2 .+ sin.(x)
        err = feval(dim2df2, x) - g(x)
        @test size(vscale(dim2df2)) == (1, 1) &&
              (mnorm(vec(err), Inf) < 10 * maximum(vscale(dim2df2) * eps()))

        # DIM option should return an empty chebtech for non-array-valued input.
        f = make(testclass, x -> x^3)
        dim2df = diff(f, 1, 2)
        @test isempty(dim2df.coeffs)

        # Check for #1641.
        f = make(testclass, x -> [1 + x + x^2, 1 - x + 2 * x^2])
        df = diff(f)
        err = mnorm(df.coeffs - [1 -1; 2 4], "fro")
        tol = 10 * eps()
        @test err < tol
    end
end

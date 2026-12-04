# Port of tests/trigtech/test_diff.m
using ChebfunCore, Test, LinearAlgebra, Random
using ChebfunCore: make, techPref, vscale, evalop

@testset "trigtech/diff" begin
    pref = techPref(TrigTech)

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Spot-check derivatives for a couple of functions.
    f = make(TrigTech, ValsCoeffs(nothing, [-0.25, 0.75]))
    df = diff(f)
    df_coeffs_exact = [0.25 * pi * im, 0]
    @test norm(df.coeffs - df_coeffs_exact, Inf) < eps() * norm(df_coeffs_exact, Inf)

    f = make(TrigTech, x -> exp(cos(pi * x)), nothing, pref)
    df = diff(f)
    df_exact = x -> -pi * sin(pi * x) * exp(cos(pi * x))
    err = df_exact.(x) - feval(df, x)
    @test norm(err, Inf) < 1e3 * vscale(df)[1] * eps()

    let a = 10, b = 20
        f = make(TrigTech, x -> cos(a * pi * sin(b * pi * x)), nothing, pref)
        df = diff(f)
        df_exact = x -> -pi^2 * a * b * cos(b * pi * x) * sin(a * pi * sin(b * pi * x))
        err = df_exact.(x) - feval(df, x)
        @test norm(err, Inf) < 1e4 * vscale(df)[1] * eps()
    end

    f = make(TrigTech, x -> exp(-50 * x^2), nothing, pref)
    df = diff(f)
    df_exact = x -> -100 * x * exp(-50 * x^2)
    err = df_exact.(x) - feval(df, x)
    @test norm(err, Inf) < 100 * vscale(df)[1] * eps()

    let a1 = 4, b1 = 3, a2 = 6, b2 = 4
        f = make(TrigTech, x -> cos(a1 * pi * sin(b1 * pi * x)) + im * cos(a2 * pi * sin(b2 * pi * x)), nothing, pref)
        df = diff(f)
        df_exact = x -> -pi^2 * a1 * b1 * cos(b1 * pi * x) * sin(a1 * pi * sin(b1 * pi * x)) -
                        im * pi^2 * a2 * b2 * cos(b2 * pi * x) * sin(a2 * pi * sin(b2 * pi * x))
        err = df_exact.(x) - feval(df, x)
        @test norm(err, Inf) < 1e3 * vscale(df)[1] * eps()
    end

    # Verify that calling diff() gives the same answer as direct construction.
    f = make(TrigTech, x -> 1 / 21 / pi * cos(21 * pi * x), nothing, pref)
    df = make(TrigTech, x -> -sin(21 * pi * x), nothing, pref)
    err = diff(f) - df
    @test norm(err.coeffs, Inf) < 100 * vscale(df)[1] * eps()

    # Verify basic differentiation rules.
    f = make(TrigTech, x -> exp(1) - exp(cos(3 * pi * x)), nothing, pref)
    df = diff(f)
    g = make(TrigTech, x -> exp(-sin(2 * pi * x)), nothing, pref)
    dg = diff(g)
    tol_f = 10 * vscale(df)[1] * eps()
    tol_g = 10 * vscale(dg)[1] * eps()

    errfn = diff(f + g) - (df + dg)
    err = feval(errfn, x)
    @test norm(err, Inf) < 10 * max(tol_f, tol_g)

    errfn = diff(f .* g) - (f .* dg + g .* df)
    err = feval(errfn, x)
    @test norm(err, Inf) < length(f) * max(tol_f, tol_g)

    constf = make(TrigTech, x -> 1.0, nothing, pref)
    dconst = diff(constf)
    err = feval(dconst, x)
    @test norm(err, Inf) == 0

    # Check higher-order derivatives.  (NB:  We relax the tolerance by n + 1
    # factors of 10, where n is the number of derivatives taken.)
    f = make(TrigTech, x -> exp(cos(4 * pi * x)) - 1, nothing, pref)
    df2 = diff(f, 2)
    df2_exact = x -> -16 * pi^2 * exp(cos(4 * pi * x)) * (cos(4 * pi * x) + cos(4 * pi * x)^2 - 1)
    err = df2_exact.(x) - feval(df2, x)
    @test norm(err, Inf) < 1e3 * vscale(df2)[1] * eps()

    f = make(TrigTech, x -> sin(pi * x), nothing, pref)
    df6 = diff(f, 6)
    df6_exact = -pi^6 * f
    err = feval(df6_exact, x) - feval(df6, x)
    @test norm(err, Inf) < 100 * vscale(df6)[1] * eps()

    f = make(TrigTech, x -> (1 / 10 / pi) * cos(10 * pi * sin(pi * x)), nothing, pref)
    df5 = diff(f, 5)
    err = feval(df5, [-1.0, 1.0])  # Odd derivatives of this function vanish at +-1
    @test norm(err, Inf) < 1e3 * vscale(df5)[1] * eps()

    # Check operation for array-valued chebtech objects.
    f = make(TrigTech, x -> [exp(-50 * x^2), sin(4 * pi * (x - 0.2)), im * exp(cos(pi * x))], nothing, pref)
    df = diff(f)
    df_exact = x -> [-100 * x * exp(-50 * x^2), 4 * pi * cos(4 * pi * (x - 0.2)), -pi * im * sin(pi * x) * exp(cos(pi * x))]
    err = feval(df, x) - evalop(df_exact, x)
    @test norm(vec(err), Inf) < 100 * maximum(vscale(df) .* eps())

    # DIM option.
    dim2df = diff(f, 1, 2)
    g = x -> [(sin(4 * pi * (x - 0.2)) - exp(-50 * x^2)), (im * exp(cos(pi * x)) - sin(4 * pi * (x - 0.2)))]
    err = feval(dim2df, x) - evalop(g, x)
    @test size(vscale(dim2df)) == (1, 2) && (norm(vec(err), Inf) < 100 * maximum(vscale(dim2df) .* eps()))

    dim2df2 = diff(f, 2, 2)
    g = x -> exp(-50 * x^2) - 2 * sin(4 * pi * (x - 0.2)) + im * exp(cos(pi * x))
    err = feval(dim2df2, x) - g.(x)
    @test size(vscale(dim2df2)) == (1, 1) && (norm(vec(err), Inf) < 1e3 * maximum(vscale(dim2df2) .* eps()))

    # DIM option should return an empty trigtech for non-array-valued input.
    f = make(TrigTech, x -> sin(pi * x))
    dim2df = diff(f, 1, 2)
    @test isempty(dim2df.coeffs)

    # even example with complex coefficients
    f = make(TrigTech, ValsCoeffs(nothing, [1 + 1im, 1 - 1im]))
    df = diff(f)
    df_coeffs_exact = [-pi * im * (1 + 1im), 0]
    @test norm(df.coeffs - df_coeffs_exact, Inf) < eps() * norm(df_coeffs_exact, Inf)
end

# Port of tests/bndfun/test_mrdivide.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, innerProduct
using Base: get

@testset "bndfun/mrdivide" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))
    s = x -> x isa AbstractArray ? x[1] : x      # 1x1 result -> scalar
    errid = function (fn)
        try
            fn()
            return ""
        catch ME
            return ME isa ChebfunError ? ME.identifier : sprint(showerror, ME)
        end
    end

    # Set a domain
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    # Random number to use as a scalar constant.
    alpha = -0.194758928283640 + 0.075474485412665im

    # Check division of a BNDFUN object by a numeric array.

    f_op = x -> [sin(x), cos(x)]
    f = bndfun(f_op, MStruct(domain = dom), pref)
    @test isnan(f / 0)

    g = f / alpha
    g_exact = x -> [sin.(x) cos.(x)] ./ alpha
    @test norm(vec(feval(g, x) - g_exact(x)), Inf) < 10 * vsm(g) * eps()

    # A "least-squares" case where the solution is obvious.
    I2 = [1.0 0.0; 0.0 1.0]
    g = f / I2
    err = g * I2 - f
    @test maximum(abs.(feval(err, x))) < 1e2 * vsm(g) * eps()

    # A less trivial least-squares case for which we still know the answer.
    A = [1 1]
    g = f / A
    g_exact = x -> (sin(x) + cos(x)) / 2
    @test norm(feval(g, x) - g_exact.(x), Inf) < 1e2 * vsm(g) * eps()

    # Check division of a numeric array by a BNDFUN object.

    f = bndfun(x -> sin(x), MStruct(domain = dom), pref)
    g = alpha / f
    @test abs(s(innerProduct(f, g)) - alpha) < 10 * vsm(g) * eps()

    f = bndfun(x -> [sin(2 * pi * x), cos(2 * pi * x)], MStruct(domain = dom), pref)
    g = [1 1] / f
    g_exact = x -> (2 / 9) * (sin(2 * pi * x) + cos(2 * pi * x))
    @test norm(feval(g, x) - g_exact.(x), Inf) < 1e2 * vsm(g) * eps()

    # Check error conditions.

    # Catch dimension mismatch errors.
    @test errid(() -> f / [1 2 3]) == "CHEBFUN:BNDFUN:mrdivide:size"

    # Can't do f/g if both f and g are BNDFUN objects.
    f = bndfun(x -> sin(x), MStruct(domain = dom), pref)
    g = bndfun(x -> cos(x), MStruct(domain = dom), pref)
    @test errid(() -> f / g) == "CHEBFUN:BNDFUN:mrdivide:bndfunDivBndfun"

    # Can't call mrdivide on a bndfund and a non-BNDFUN or non-double
    # object.
    f = bndfun(x -> sin(x), MStruct(domain = dom), pref)
    @test errid(() -> f / true) == "CHEBFUN:BNDFUN:mrdivide:badArg"
end

# Port of tests/bndfun/test_restrict.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, restrict, mnorm, mpower, linspace
using Base: get

@testset "bndfun/restrict" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))
    errid = function (fn)
        try
            fn()
            return ""
        catch ME
            return ME isa ChebfunError ? ME.identifier : sprint(showerror, ME)
        end
    end

    # Spot-check restriction of a given function to a given subinterval.
    test_spotcheck_restrict = function (fun_op, dom, subint, data, pref)
        local f, g, a, b, x, M, y_exact, y_approx
        # Perform restriction.
        data = data === nothing ? MStruct() : copy(data)
        data.domain = dom
        f = bndfun(fun_op, data, pref)
        g = restrict(f, subint)

        a = subint[1]
        b = subint[2]

        # Sample on a grid of 100 points and check for accuracy.
        x = linspace(a, b, 100)
        M = ChebfunCore.evalop(fun_op, x)
        y_exact = size(M, 2) == 1 ? vec(M) : M
        y_approx = feval(g, x)

        return mnorm(y_exact - y_approx, Inf) < 8e4 * vsm(f) * eps()
    end

    # Set the domain
    dom = [-2.0, 7.0]

    # Check behavior for empty inputs.
    f = bndfun()
    f = restrict(f, [-0.5, 0.5])
    @test isempty(f)

    # Check behaviour for non-subinterval inputs.
    f = bndfun(x -> sin(x), MStruct(domain = dom), pref)
    g = restrict(f, dom)
    @test isequal(f, g)

    @test errid(() -> restrict(f, [dom[1] - 1, dom[2] + 1])) == "CHEBFUN:BNDFUN:restrict:badInterval"

    @test errid(() -> restrict(f, [-Inf, 1])) == "CHEBFUN:BNDFUN:restrict:badInterval"

    @test errid(() -> restrict(f, [-1, -0.25, 0.3, 0.1, 1])) == "CHEBFUN:BNDFUN:restrict:badInterval"

    # Check whether restriction actually results in a BNDFUN on the correct
    # domain.
    g = restrict(f, [2, 3])
    @test all(g.domain .== [2, 3])

    # Spot-check a few functions
    @test test_spotcheck_restrict(x -> exp(x) - 1, dom, [-2, 4], nothing, pref)
    @test test_spotcheck_restrict(x -> 1 / (1 + x^2), dom, [-0.7, 0.9], nothing, pref)
    @test test_spotcheck_restrict(x -> cos(1e3 * x), dom, [0.1, 0.5], nothing, pref)
    @test test_spotcheck_restrict(t -> sinh(t * exp(2 * pi * im / 6)), dom, [-0.4, 1], nothing, pref)

    # Check multiple subinterval restriction.
    f = bndfun(x -> sin(x) + sin(x^2), MStruct(domain = dom), pref)
    g = restrict(f, [-1.7, 2.3, 6.8])
    h1 = restrict(f, [-1.7, 2.3])
    h2 = restrict(f, [2.3, 6.8])
    x = linspace(-1, 1, 100)
    err1 = norm(feval(g[1] - h1, x), Inf)
    err2 = norm(feval(g[2] - h2, x .+ 4), Inf)
    tol = 1e3 * eps()
    @test err1 < tol && err2 < tol

    # Check whether restriction actually results in a BNDFUN on the correct
    # domain.
    g = restrict(f, [2, 3, 5])
    @test all((g[1].domain .== [2, 3]) .& (g[2].domain .== [3, 5]))

    # Check operation for array-valued functions.
    @test test_spotcheck_restrict(x -> [sin(x), cos(x), exp(x)], dom, [-1, -0.7], nothing, pref)

    f = bndfun(x -> [sin(x), cos(x)], MStruct(domain = dom), pref)
    g = restrict(f, [-0.6, 0.1, 1])
    h1 = restrict(f, [-0.6, 0.1])
    h2 = restrict(f, [0.1, 1])
    x = linspace(-0.5, 0, 100)
    err1 = mnorm(feval(g[1] - h1, x), Inf)
    err2 = mnorm(feval(g[2] - h2, x .+ 0.7), Inf)
    tol = 10 * eps()
    @test err1 < tol && err2 < tol

    # Test on singular function:

    pow = -0.5
    op = x -> mpower(x - dom[1], pow) * sin(x)
    pref.blowup = true
    data = MStruct()
    data.exponents = [pow, 0]
    @test test_spotcheck_restrict(op, dom, [-1, -0.7], data, pref)
end

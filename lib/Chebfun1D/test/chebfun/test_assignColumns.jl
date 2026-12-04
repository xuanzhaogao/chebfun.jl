# Port of tests/chebfun/test_assignColumns.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

# Identifier of the error thrown by f() ("" if none).
function _assignColumns_errid(f)
    try
        f()
    catch e
        return e isa ChebfunError ? e.identifier : string(typeof(e))
    end
    return ""
end

@testset "chebfun/assignColumns" begin
    pref = chebfunpref()

    funlist = (chebfun, quasimatrix)

    for k in 1:2
        myfun = funlist[k]

        # Generate a few random points to use as test values.
        seedRNG(6178)
        x = 2 .* rand(10) .- 1

        # Check a few examples.
        f = myfun(x -> [sin(x), cos(x), exp(x)], [-1, 0, 1], pref)
        g = myfun(x -> x, [-1, 1], pref)

        h = assignColumns(f, 1, g)
        h_exact = x -> [x cos.(x) exp.(x)]
        err = feval(h, x) - h_exact(x)
        @test norm(vec(err), Inf) < 10 * vscale(h) * eps()

        h = assignColumns(f, 3, g)
        h_exact = x -> [sin.(x) cos.(x) x]
        err = feval(h, x) - h_exact(x)
        @test norm(vec(err), Inf) < 10 * vscale(h) * eps()

        g = myfun(x -> [x, x^2], [-1, 0, 1], pref)

        h = assignColumns(f, [3, 1], g)
        h_exact = x -> [x .^ 2 cos.(x) x]
        err = feval(h, x) - h_exact(x)
        @test norm(vec(err), Inf) < 10 * vscale(h) * eps()

        h = assignColumns(f, [2, 2], g)
        h_exact = x -> [sin.(x) x .^ 2 exp.(x)]
        err = feval(h, x) - h_exact(x)
        @test norm(vec(err), Inf) < 10 * vscale(h) * eps()

        g = myfun(x -> [x, x^2, x^3], [-1, -0.5, 0.5, 1], pref)

        h = assignColumns(f, [1, 2, 3], g)
        h_exact = x -> [x x .^ 2 x .^ 3]
        err = feval(h, x) - h_exact(x)
        @test norm(vec(err), Inf) < 10 * vscale(h) * eps()

        hc = assignColumns(f, ":", g)
        @test isequal(hc, h)

        h = assignColumns(f, [2, 1], [-0.5 0.5])
        h_exact = x -> [(0.5 .+ 0 .* x) (-0.5 .+ 0 .* x) exp.(x)]
        err = feval(h, x) - h_exact(x)
        @test norm(vec(err), Inf) < 10 * vscale(h) * eps()

        h = assignColumns(transpose(f), [2, 1], [-0.5; 0.5])
        h_exact = x -> permutedims([(0.5 .+ 0 .* x) (-0.5 .+ 0 .* x) exp.(x)])
        err = feval(h, x) - h_exact(x)
        @test norm(vec(err), Inf) < 10 * vscale(h) * eps()

        # Check error conditions.
        @test _assignColumns_errid(() -> assignColumns(f, [1, 2, 3], transpose(g))) ==
              "CHEBFUN:CHEBFUN:assignColumns:numCols"

        @test _assignColumns_errid(() -> assignColumns(f, [1, 2], g)) ==
              "CHEBFUN:CHEBFUN:assignColumns:numCols"

        @test _assignColumns_errid(() -> begin
            g2 = myfun(x -> [x, x^2, x^3], [0, 1], pref)
            assignColumns(f, [1, 2, 3], g2)
        end) == "CHEBFUN:CHEBFUN:assignColumns:domain"

        # Test assign outside of dimension of f:
        h = assignColumns(f, [1, 2, 4], g)
        h_exact = x -> [x x .^ 2 exp.(x) x .^ 3]
        err = feval(h, x) - h_exact(x)
        @test norm(vec(err), Inf) < 10 * vscale(h) * eps()

        ## Test for function defined on unbounded domain:

        # Functions on [-inf b]:

        # Set the domain:
        dom = [-Inf, -3 * pi]
        domCheck = [-1e6, -3 * pi]

        # Generate a few random points to use as test values:
        x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

        # Array-valued function:
        op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
        opg = x -> exp(-x^2)
        oph = x -> [exp.(x) exp.(-x .^ 2) (1 .- exp.(x)) ./ x]

        f = myfun(op, dom)
        g = myfun(opg, dom)
        h = assignColumns(f, 2, g)
        err = feval(h, x) - oph(x)
        @test opnorm(err, Inf) < 1e2 * vscale(h) * eps()

        ## Test removing columns (#889)

        x = chebfun(x -> x)
        xx = [x 2 * x]
        if k == 2
            xx = cheb2quasi(xx)
        end
        # (MATLAB xx(:,2) = [] calls assignColumns(xx, 2, []).)
        xx = assignColumns(xx, 2, [])
        @test numColumns(xx) == 1 && norm(x - xx) < eps()

        x = chebfun(x -> x)
        xx = [x 2 * abs(x)]
        if k == 1
            xx = quasi2cheb(xx)
        end
        xx = assignColumns(xx, 2, [])
        @test numColumns(xx) == 1 && norm(x - xx) < eps()
    end
end

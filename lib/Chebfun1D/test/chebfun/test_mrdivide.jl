# Port of tests/chebfun/test_mrdivide.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: normest
using Chebfun1D: chebpoly, legpoly

@testset "chebfun/mrdivide" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    seedRNG(6178)
    xr = 2 .* rand(100) .- 1

    T = restrict(chebpoly(0:3), [-1, -0.5, 0, 0.5, 1])
    L = restrict(legpoly(0:3), [-1, 0, 1])

    ## Scalar A:
    @test normest(T / 2 - 0.5 * T) < 10 * eps()

    ## Numeric A:
    B = T
    A = [1.0 2 3 4]                     # (1:4)
    x = mrdivide(A, B, "ls")
    x0 = feval(x, 0)
    x0_true = -2.625
    @test abs(first(x0) - x0_true) < 100 * eps()

    A = Matrix(1.0I, 4, 4)
    X = mrdivide(A, L, "ls")
    X0 = feval(X, 0)
    @test norm(vec(X0) - [0.5, 0, -1.25, 0]) < 1e2 * eps()

    ## ~Transposed A:
    A = T
    B = [1.0 2 3 4]
    x = mrdivide(A, B, "ls")
    x0 = feval(x, 0)
    x0_true = -1 / 15
    @test abs(first(x0) - x0_true) < 10 * eps()

    ## Else:
    X = mrdivide(transpose(T), transpose(L), "ls")
    C = diagm([1, 1, 4 / 3, 8 / 5])
    C[3, 1] = -1 / 3
    C[4, 2] = -3 / 5
    @test opnorm(X - C, Inf) < 1e2 * eps()

    ## Test for singular functions:

    # [INF x 1] * scalar = [INF x 1] => column SINGFUN/scalar:
    f = chebfun(x -> sin(20 * x) / (x + 1), "exps", [-1, 0], "splitting", "on")
    g = f / 3
    op = x -> sin(20 * x) / (3 * (x + 1))
    g_vals = feval(g, xr)
    g_exact = op.(xr)
    err = g_vals - g_exact
    @test norm(err, Inf) < 1e5 * vscale(g) * eps()

    # [1 x INF] * [INF x 1] = scalar => scalar/column SINGFUN:
    f = chebfun(x -> (sin(100 * x)^2 + 1) / (1 - x)^0.4, "exps", [0, -0.4], "splitting", "on")
    g = mrdivide(5, f, "ls")
    err = abs(first(g * f) - 5)
    tol = 100 * vscale(g) * eps()
    @test abs(err) < tol

    # SCALAR * [1 x INF] = [1 x INF] => row SINGFUN/row SINGFUN:
    f = chebfun(x -> (sin(30 * x)^2 + 1) / (1 - x)^0.3, "exps", [0, -0.3], "splitting", "on")
    f = transpose(f)
    g = chebfun(x -> 9 * (sin(30 * x)^2 + 1) / (1 - x)^0.3, "exps", [0, -0.3], "splitting", "on")
    g = transpose(g)
    h = mrdivide(g, f, "ls")
    err = first(h) - 9
    tol = 100 * vscale(f) * eps()
    @test abs(err) < tol

    ## Test for functions defined on unbounded domain:

    # Set the domain:
    dom = [-Inf, 3 * pi]
    domCheck = [-1e6, 3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Case 1: X*B = A, where B is a scalar and A is an array-valued UNBNDFUN
    #         ==> X = A/B, i.e. UNBNDFUN / double

    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    A = chebfun(op, dom)
    B = 3
    X = mrdivide(A, B, "ls")
    opExact = x -> [exp(x) / 3, x * exp(x) / 3, (1 - exp(x)) / (3 * x)]
    XVals = feval(X, x)
    XExact = permutedims(reduce(hcat, opExact.(x)))
    err = XVals - XExact
    @test opnorm(err, Inf) < 1e2 * maximum(eps() * vscale(X))

    ## #1111

    @test try
        f = chebfun(x -> exp(x))
        g = 0
        f / g
        false
    catch ME
        occursin("divisionByZero", ME.identifier)
    end

    # [TODO]: Revive the test for UNBNDFUN / numerical matrix (commented out
    # in the MATLAB test).
end

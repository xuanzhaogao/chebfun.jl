# Port of tests/chebfun/test_mldivide.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: normest
using Chebfun1D: chebpoly, legpoly

@testset "chebfun/mldivide" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    seedRNG(6178)
    xr = 2 .* rand(100) .- 1

    T = restrict(chebpoly(0:3), [-1, -0.5, 0, 0.5, 1])
    L = restrict(legpoly(0:3), [-1, 0, 1])

    ## Scalar A:
    @test normest(2 \ T - 0.5 * T) < 10 * eps()

    ## Numeric A:
    B = transpose(T)
    A = collect(1.0:4)                   # (1:4).'
    x = A \ B
    x0 = feval(x, 0)
    x0_true = -1 / 15
    @test abs(first(x0) - x0_true) < 10 * eps()

    A = Matrix(1.0I, 4, 4)
    X = A \ B
    X0 = feval(X, 0)
    @test norm(vec(X0) - [1, 0, -1, 0]) < 10 * eps()

    ## Transposed A:
    A = transpose(T)
    B = collect(1.0:4)
    X = A \ B
    X0 = feval(X, 0)
    X0_true = -2.625
    @test abs(first(X0) - X0_true) < 100 * eps()

    ## Else

    X = T \ L
    C = diagm([1, 1, 0.75, 0.625])
    C[1, 3] = 0.25
    C[2, 4] = 0.375
    @test opnorm(X - C, Inf) < 10 * eps()

    ## Test a bug from #437

    x = chebfun(x -> x)
    A = nothing
    for j in 0:6
        xj = -1 + j / 4
        col = max(0, 1 - 4 * abs(x - xj))
        A = A === nothing ? col : [A col]
    end
    u = A \ x
    expected = [
        -0.999851249504164
        -0.750297500991670
        -0.498958746529156
        -0.253867512891710
        0.014428798095994
        0.196152320507735
        0.700961919873066]
    err = norm(vec(u) - expected, Inf)
    @test err < 1e3 * eps()

    ## Test on SINGFUN:

    # scalar * [1 x INF] = [1 x INF] => scalar\row SINGFUN:
    f = chebfun(x -> sin(20 * x) / (x + 1), "exps", [-1, 0], "splitting", "on")
    f = transpose(f)
    g = 3 \ f
    op = x -> sin(20 * x) / (3 * (x + 1))
    g_vals = feval(g, xr)
    g_exact = op.(xr)
    err = vec(g_vals) - g_exact
    @test norm(err, Inf) < 1e5 * vscale(g) * eps()

    # [1 x INF] * [INF x 1] = scalar => row SINGFUN\scalar:
    f = chebfun(x -> (sin(100 * x)^2 + 1) / ((x + 1)^0.25), "exps", [-0.25, 0], "splitting", "on")
    f = transpose(f)
    g = f \ 3
    err = first(f * g) - 3
    @test abs(err) < 10 * vscale(g) * eps()

    # [INF x 1] * SCALAR = [INF x 1] => column SINGFUN\column SINGFUN:
    f = chebfun(x -> 3 * (x^2 + 3) / (x + 1)^0.4, "exps", [-0.4, 0], "splitting", "on")
    g = chebfun(x -> (x^2 + 3) / (x + 1)^0.4, "exps", [-0.4, 0], "splitting", "on")
    h = f \ g
    err = h .- 1 / 3
    @test norm(err, Inf) < vscale(f) * eps()

    # [TODO]: Revive the test for functions defined on unbounded domains
    # (commented out in the MATLAB test).
end

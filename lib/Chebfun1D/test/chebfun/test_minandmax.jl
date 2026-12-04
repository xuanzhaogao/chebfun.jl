# Port of tests/chebfun/test_minandmax.m
# (MATLAB [y, x] = minandmax(f) is `y, x = minandmax(f)`; MATLAB max ignores
# NaN: mmax.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: minandmax, linspace, mmax
using Chebfun1D: mgamma

@testset "chebfun/minandmax" begin
    # (A MATLAB cell array of constants {c1, c2, ...} is a tuple (c1, c2, ...).)
    pref = chebfunpref()

    # Check empty case.
    y, x = minandmax(chebfun())
    @test isempty(y) && isempty(x)                              # pass(1)

    # Check operation without breakpoints.
    f = chebfun(x -> ((x - 0.2)^3 - (x - 0.2) + 1) * sec(x - 0.2), pref)
    y, x = minandmax(f)
    y_exact = [0.710869767377087; 1.884217141925336]
    @test all(abs.(vec(y) - y_exact) .<= 10 * vscale(f) * eps()) &&
          all(abs.(vec(feval(f, x)) - y_exact) .<= 10 * vscale(f) * eps())   # pass(2)

    # Check operation with breakpoints.
    f = chebfun(x -> ((x - 0.2)^3 - (x - 0.2) + 1) * sec(x - 0.2),
                linspace(-1, 1, 10), pref)
    y, x = minandmax(f)
    y_exact = [0.710869767377087; 1.884217141925336]
    @test all(abs.(vec(y) - y_exact) .<= 10 * vscale(f) * eps()) &&
          all(abs.(vec(feval(f, x)) - y_exact) .<= 10 * vscale(f) * eps())   # pass(3)

    # Check operation for complex-valued chebfuns.
    f = chebfun([x -> exp((1 + im) * x), x -> 1 - x / 10], [-1, 0, 1], pref)
    y, x = minandmax(f)
    y_exact = [exp(-1 - im); 1]
    err1 = abs.(vec(y) - y_exact)
    err2 = abs.(vec(feval(f, x)) - y_exact)
    @test all(err1 .<= 10 * vscale(f) * eps()) &&
          all(err2 .<= 10 * vscale(f) * eps())                  # pass(4)

    # Check operation for pointValues.
    f = chebfun((-1, 1, 2), [-1, 0, 1, 2])
    y, _ = minandmax(f)
    @test vec(y) == [-1; 2]                                     # pass(5)

    pv = copy(f.pointValues)
    pv[1, 1] = 10
    pv[3, 1] = -10
    f.pointValues = pv
    y, x = minandmax(f)
    @test vec(y) == [-10; 10] && vec(x) == [1; -1]              # pass(6)

    # Check computation of local extrema.
    f = chebfun(x -> sin(x)^2 + sin(x^2), [0, 4])
    y, x = minandmax(f, "local")
    y_exact = [0
               1.923771282655145
               -0.342247088203205
               1.117294907913736
               -0.971179645473729
               1.343997479566445
               0.284846700239241]
    x_exact = [0
               1.323339426259694
               2.220599667639221
               2.781195946808315
               3.308480466603983
               3.776766383330969
               4.000000000000000]
    # (MATLAB: numel(y == 7), which is always true for nonempty y.)
    @test length(y) == 7 && norm(vec(y) - y_exact, Inf) < 10 * vscale(f) * eps()   # pass(7)

    # Check operation for array-valued chebfuns.
    f = chebfun(x -> [sin(10 * x), cos(10 * x), exp(x)], [-1, -0.5, 0.5, 1])
    y, x = minandmax(f)
    y_exact = [-1 -1 exp(-1); 1 1 exp(1)]
    fx = feval(f, vec(x))
    fx = [fx[1:2, 1] fx[3:4, 2] fx[5:6, 3]]
    @test all(abs.(vec(y) - vec(y_exact)) .<= 10 * vscale(f) * eps()) &&
          all(abs.(vec(fx) - vec(y_exact)) .<= 10 * vscale(f) * eps())   # pass(8)

    f = chebfun(x -> [exp((1 + im) * x), sec(im * (x - 0.5))], [-1, 0, 1], pref)
    y, x = minandmax(f)
    y_exact = [exp(-1 - im) sec(-1.5im); exp(1 + im) 1]
    fx = feval(f, vec(x))
    fx = [fx[1:2, 1] fx[3:4, 2]]
    @test all(abs.(vec(y) - vec(y_exact)) .<= 10 * vscale(f) * eps()) &&
          all(abs.(vec(fx) - vec(y_exact)) .<= 10 * vscale(f) * eps())   # pass(9)

    op = x -> sin(x)^2 + sin(x^2)
    f = chebfun(x -> [op(x), op(x / 2)], [0, 4])
    y, x = minandmax(f, "local")
    y_exact = [0 0
               1.923771282655145 1.923771282655145
               -0.342247088203205 0.070019315123878
               1.117294907913736 NaN
               -0.971179645473729 NaN
               1.343997479566445 NaN
               0.284846700239241 NaN]
    x_exact = [0 0
               1.323339426259694 2.646678852519388
               2.220599667639221 4.000000000000000
               2.781195946808315 NaN
               3.308480466603983 NaN
               3.776766383330969 NaN
               4.000000000000000 NaN]
    fx1 = feval(f, x_exact[:, 1])
    fx2 = feval(f, x_exact[1:3, 2])
    @test size(y) == (7, 2) &&
          all(isnan.(y[4:end, 2])) && all(isnan.(x[4:end, 2]))  # pass(10)
    @test norm(y[:, 1] - y_exact[:, 1], Inf) < 10 * vscale(f) * eps() &&
          norm(y[1:3, 2] - y_exact[1:3, 2], Inf) < 10 * vscale(f) * eps() &&
          norm(fx1[:, 1] - y_exact[:, 1], Inf) < 10 * vscale(f) * eps() &&
          norm(fx2[:, 2] - y_exact[1:3, 2], Inf) < 10 * vscale(f) * eps()   # pass(11)

    ## Test on singular function: piecewise smooth chebfun - splitting on.

    dom = [-2.0, 7.0]
    pow = -0.5
    op = x -> (x - dom[1])^pow * (sin(300 * x)^2)
    f = chebfun(op, dom, "exps", [pow, 0], "splitting", "on")
    y, x = minandmax(f)
    y_exact = [0; Inf]
    fx = op.(vec(x))
    # (Inf - Inf = NaN, which MATLAB's max ignores: mmax.)
    @test (mmax(abs.(vec(y) - y_exact)) < 1e4 * eps()) &&
          (mmax(abs.(fx - y_exact)) < 1e4 * eps())              # pass(12)

    ## Tests on function defined on unbounded domain:

    # Doubly-infinite domain:

    # Set the domain:
    dom = [-Inf, Inf]

    op = x -> (1 - exp(-x^2)) / x
    f = chebfun(op, dom)
    vals, pos = minandmax(f)
    # These exact solutions are obtained using Mathematica:
    vExact = [-0.6381726863389515; 0.6381726863389515]
    pExact = [-1.120906422778534; 1.120906422778534]
    errV = vec(vals) - vExact
    errP = vec(pos) - pExact
    @test (norm(errV, Inf) < 1e2 * eps() * vscale(f)) &&
          (norm(errP, Inf) < 1e2 * eps() * vscale(f))           # pass(13)

    ## from #824
    # (MATLAB: chebfun('gamma(x)', ...); MATLAB's gamma is Inf at the poles
    # -1, -2, ..., where Julia's gamma throws: mgamma.)
    gam = chebfun(x -> mgamma(x), [-4, 4], "blowup", "on", "splitting", "on")
    mm = minandmax(1 ./ gam)[1]
    @test norm(vec(mm) - [-1.125953228398760; 4.079508980001102]) < 1e4 * eps()   # pass(14)
end

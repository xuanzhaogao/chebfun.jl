# Port of tests/chebfun/test_max.m
# (MATLAB [y, x] = max(f) is `y, x = findmax(f)`, [y, x] = max(f, 'local') is
# `findmax(f, "local")`, max(f, [], dim) is `max(f, nothing, dim)`.  MATLAB
# max of numbers where one is complex compares abs, then angle: `cmax`.
# MATLAB norm of a matrix: mnorm.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: cheb2quasi
using ChebfunCore: linspace, mnorm

@testset "chebfun/max" begin
    # (A MATLAB cell array of constants {c1, c2, ...} is a tuple (c1, c2, ...).)
    pref = chebfunpref()

    # MATLAB try/catch checking ME.identifier.
    function throws_id(fn, id)
        try
            fn()
            return false
        catch ME
            ME isa ChebfunError || rethrow()     # (show unexpected errors)
            return ME.identifier == id
        end
    end

    # MATLAB max(a, b) when the comparison is complex: larger abs, ties broken
    # by the larger angle.
    cmax(a, b) = (abs(b) > abs(a) || (abs(b) == abs(a) && angle(b) > angle(a))) ?
                 complex(b) : complex(a)

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    xr = 2 .* rand(100) .- 1

    # Check empty case.
    y, x = findmax(chebfun())
    @test isempty(y) && isempty(x)                              # pass(1)

    # Check operation without breakpoints.
    f = chebfun(x -> ((x - 0.2)^3 - (x - 0.2) + 1) * sec(x - 0.2), pref)
    y, x = findmax(f)
    y_exact = 1.884217141925336
    @test all(abs.(y .- y_exact) .<= 10 * vscale(f) * eps()) &&
          all(abs.(feval(f, x) .- y_exact) .<= 10 * vscale(f) * eps())   # pass(2)

    # Check operation with breakpoints.
    f = chebfun(x -> ((x - 0.2)^3 - (x - 0.2) + 1) * sec(x - 0.2),
                linspace(-1, 1, 10), pref)
    y, x = findmax(f)
    y_exact = 1.884217141925336
    @test all(abs.(y .- y_exact) .<= 10 * vscale(f) * eps()) &&
          all(abs.(feval(f, x) .- y_exact) .<= 10 * vscale(f) * eps())   # pass(3)

    # Check operation for complex-valued chebfuns.
    f = chebfun([x -> exp((1 + im) * x), x -> 1 - x / 10], [-1, 0, 1], pref)
    y, x = findmax(f)
    y_exact = 1
    @test all(abs.(y .- y_exact) .<= 10 * vscale(f) * eps()) &&
          all(abs.(feval(f, x) .- y_exact) .<= 10 * vscale(f) * eps())   # pass(4)

    # Check operation for impulses.
    f = chebfun((-1, 1, 2), [-1, 0, 1, 2])
    y, _ = findmax(f)
    @test y == 2                                                # pass(5)

    pv = copy(f.pointValues)
    pv[1, 1] = 10
    pv[3, 1] = -10
    f.pointValues = pv
    y, x = findmax(f)
    @test (y == 10) && (x == -1)                                # pass(6)

    # Check computation of local extrema.
    f = chebfun(x -> sin(x)^2 + sin(x^2), [0, 4])
    y, x = findmax(f, "local")
    y_exact = [1.923771282655145
               1.117294907913736
               1.343997479566445]
    x_exact = [1.323339426259694
               2.781195946808315
               3.776766383330969]
    # (MATLAB: numel(y == 3), which is always true for nonempty y.)
    @test length(y) == 3 && norm(vec(y) - y_exact, Inf) < 10 * vscale(f) * eps()   # pass(7)

    # Check operation for array-valued chebfuns.
    f = chebfun(x -> [sin(10 * x), cos(10 * x), exp(x)], [-1, -0.5, 0.5, 1])
    y, x = findmax(f)
    y_exact = [1 1 exp(1)]
    fx = feval(f, vec(x))
    fx = [fx[1, 1] fx[2, 2] fx[3, 3]]
    @test all(abs.(vec(y) - vec(y_exact)) .<= 10 * vscale(f) * eps()) &&
          all(abs.(vec(fx) - vec(y_exact)) .<= 10 * vscale(f) * eps())   # pass(8)

    f = chebfun(x -> [exp((1 + im) * x), sec(im * (x - 0.5))], [-1, 0, 1], pref)
    y, x = findmax(f)
    y_exact = [exp(1 + im) 1]
    fx = feval(f, vec(x))
    fx = [fx[1, 1] fx[2, 2]]
    @test all(abs.(vec(y) - vec(y_exact)) .<= 10 * vscale(f) * eps()) &&
          all(abs.(vec(fx) - vec(y_exact)) .<= 10 * vscale(f) * eps())   # pass(9)

    op = x -> sin(x)^2 + sin(x^2)
    f = chebfun(x -> [op(x), op(x / 2)], [0, 4])
    y, x = findmax(f, "local")
    y_exact = [1.923771282655145 1.923771282655145
               1.117294907913736 NaN
               1.343997479566445 NaN]
    x_exact = [1.323339426259694 2.646678852519388
               2.781195946808315 NaN
               3.776766383330969 NaN]
    fx1 = feval(f, x_exact[:, 1])
    fx2 = feval(f, [x_exact[1, 2]])     # (MATLAB: feval(f, x_exact(1,2)), a 1 x 2 row)
    @test size(y) == (3, 2) &&
          all(isnan.(y[2:end, 2])) && all(isnan.(x[2:end, 2]))  # pass(10)

    @test norm(y[:, 1] - y_exact[:, 1], Inf) < 10 * vscale(f) * eps() &&
          abs(y[1, 2] - y_exact[1, 2]) < 10 * vscale(f) * eps() &&
          norm(fx1[:, 1] - y_exact[:, 1], Inf) < 10 * vscale(f) * eps() &&
          norm(fx2[:, 2] .- y_exact[1, 2], Inf) < 10 * vscale(f) * eps()   # pass(11)

    # Test max(f, g), where f and g are chebfuns.
    f = chebfun(x -> sin(2 * pi * x), [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun(x -> cos(2 * pi * x), [-1, -0.5, 0, 0.5, 1], pref)
    h = max(f, g)
    h_exact = xs -> max.(sin.(2 * pi .* xs), cos.(2 * pi .* xs))
    @test norm(feval(h, xr) - h_exact(xr), Inf) < 10 * vscale(h) * eps()   # pass(12)

    g = chebfun(x -> exp(2 * pi * im * x), [-1, -0.5, 0, 0.5, 1], pref)
    h = max(f, g)
    h_exact = xs -> cmax.(sin.(2 * pi .* xs), exp.(2 * pi * im .* xs))
    @test norm(feval(h, xr) - h_exact(xr), Inf) < 10 * vscale(h) * eps()   # pass(13)

    # NB:  The call to complex() in this next test is to force MATLAB to do
    # complex-valued comparison where it wants to do real-valued.  This is
    # necessary because g is a complex chebfun, even though one of its columns
    # is real.
    f = chebfun(x -> [sin(2 * pi * x), cos(2 * pi * x)], [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun(x -> [exp(2 * pi * im * x), sin(2 * pi * x)], [-1, -0.5, 0, 0.5, 1], pref)
    h = max(f, g)
    h_exact = xs -> [cmax.(sin.(2 * pi .* xs), exp.(2 * pi * im .* xs)) cmax.(cos.(2 * pi .* xs), complex.(sin.(2 * pi .* xs)))]
    err = feval(h, xr) - h_exact(xr)
    @test norm(vec(err), Inf) < 10 * vscale(h) * eps()          # pass(14)

    # Check 'global' syntax.
    f = chebfun(x -> -(x - 0.1)^2 + 1, [-1, -0.5, 0, 0.5, 1], pref)
    y, x = findmax(f, "global")
    @test (abs(y - 1) < 10 * eps() * vscale(f)) &&
          (abs(feval(f, x) - 1) < 10 * eps() * vscale(f))       # pass(15)

    # Check max(f, [], dim).
    f = chebfun(x -> x)
    Q = [f -f]
    tol = vscale(Q) * eps()

    # (MATLAB implicit expansion in y - [1 1] is kept with .-)
    y_a = max(Q, nothing, 1)
    err_a = mnorm(y_a .- [1 1], Inf)
    y_q = max(cheb2quasi(Q), nothing, 1)
    err_q = mnorm(y_q .- [1 1], Inf)
    y_row = max(transpose(Q), nothing, 2)
    err_row = mnorm(y_row .- [1 1], Inf)
    @test (err_a < tol) && (err_q < tol) && (err_row < tol)     # pass(16)

    g_a = max(Q, nothing, 2)
    err_a = mnorm(g_a(xr) - abs.(xr), Inf)
    g_q = max(cheb2quasi(Q), nothing, 2)
    err_q = mnorm(g_q(xr) - abs.(xr), Inf)
    g_row = max(transpose(Q), nothing, 1)
    err_row = mnorm(g_row(xr) - permutedims(abs.(xr)), Inf)
    @test (err_a < tol) && (err_q < tol) && (err_row < tol)     # pass(17)

    @test throws_id(() -> max(Q, nothing, 3), "CHEBFUN:CHEBFUN:max:badDim")   # pass(18)

    # Check error condition.
    @test throws_id(() -> max(f, "bad"), "CHEBFUN:CHEBFUN:max:flag")          # pass(19)

    f = chebfun([x -> exp((1 + im) * x), x -> sec(im * (x - 0.5))], [-1, 0, 1])
    y, x = findmax(f)
    y_exact = 1
    tol = 10 * eps() * vscale(f)
    err1 = abs(y - y_exact)
    err2 = abs(feval(f, x) - y_exact)
    @test err1 < tol && err2 < tol                              # pass(20)

    # Ensure minimum of a constant function is returned at the middle of the domain:
    f = chebfun(7, [1, 3])
    y, x = findmax(f)
    @test (y == 7) && (x == 2)                                  # pass(21)

    ## Check max of a CHEBFUN and a scalar:
    f = chebfun(x -> [sin(x), cos(x)])
    h = max(f, 0.75)
    @test mnorm(h([-0.9, 0, 0.8, 0.9]) -
                [0.75 0.75; 0.75 1; 0.75 0.75; sin(0.9) 0.75]) < 10 * eps() * vscale(h)   # pass(22)

    ## Test on function defined on unbounded domain:

    # Functions on [a inf]:

    # Set the domain:
    dom = [1, Inf]

    op = x -> x * exp(-x)
    f = chebfun(op, dom)
    y, x = findmax(f)
    yExact = exp(-1)
    xExact = 1
    errY = y - yExact
    errX = x - xExact
    @test norm([errY, errX], Inf) < 1e3 * eps() * vscale(f)     # pass(23)
end

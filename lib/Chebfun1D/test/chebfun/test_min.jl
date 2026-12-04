# Port of tests/chebfun/test_min.m
# (MATLAB [y, x] = min(f) is `y, x = findmin(f)`, [y, x] = min(f, 'local') is
# `findmin(f, "local")`, min(f, [], dim) is `min(f, nothing, dim)`.  MATLAB
# min of numbers where one is complex compares abs, then angle: `cmin`.
# MATLAB norm of a matrix: mnorm.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: cheb2quasi
using ChebfunCore: linspace, mnorm

@testset "chebfun/min" begin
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

    # MATLAB min(a, b) when the comparison is complex: smaller abs, ties broken
    # by the smaller angle.
    cmin(a, b) = (abs(b) < abs(a) || (abs(b) == abs(a) && angle(b) < angle(a))) ?
                 complex(b) : complex(a)

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    xr = 2 .* rand(100) .- 1

    # Check empty case.
    y, x = findmin(chebfun())
    @test isempty(y) && isempty(x)                              # pass(1)

    # Check operation without breakpoints.
    f = chebfun(x -> ((x - 0.2)^3 - (x - 0.2) + 1) * sec(x - 0.2), pref)
    y, x = findmin(f)
    y_exact = 0.710869767377087
    @test all(abs.(y .- y_exact) .<= 10 * vscale(f) * eps()) &&
          all(abs.(feval(f, x) .- y_exact) .<= 10 * vscale(f) * eps())   # pass(2)

    # Check operation with breakpoints.
    f = chebfun(x -> ((x - 0.2)^3 - (x - 0.2) + 1) * sec(x - 0.2),
                linspace(-1, 1, 10), pref)
    y, x = findmin(f)
    y_exact = 0.710869767377087
    @test all(abs.(y .- y_exact) .<= 10 * vscale(f) * eps()) &&
          all(abs.(feval(f, x) .- y_exact) .<= 10 * vscale(f) * eps())   # pass(3)

    ## Check operation for complex-valued chebfuns.
    f = chebfun([x -> exp((1 + im) * x), x -> sec(im * (x - 0.5))], [-1, 0, 1], pref)
    y, x = findmin(f)
    y_exact = exp(-1 - im)
    @test all(abs.(y .- y_exact) .<= 10 * vscale(f) * eps()) &&
          all(abs.(feval(f, x) .- y_exact) .<= 10 * vscale(f) * eps())   # pass(4)

    # Check operation for pointValues.
    f = chebfun((-1, 1, 2), [-1, 0, 1, 2])
    y, _ = findmin(f)
    @test y == -1                                               # pass(5)

    pv = copy(f.pointValues)
    pv[1, 1] = 10
    pv[3, 1] = -10
    f.pointValues = pv
    y, x = findmin(f)
    @test (y == -10) && (x == 1)                                # pass(6)

    # Check computation of local extrema.
    f = chebfun(x -> sin(x)^2 + sin(x^2), [0, 4])
    y, x = findmin(f, "local")
    y_exact = [0
               -0.342247088203205
               -0.971179645473729
               0.284846700239241]
    x_exact = [0
               2.220599667639221
               3.308480466603983
               4.000000000000000]
    # (MATLAB: numel(y == 4), which is always true for nonempty y.)
    @test length(y) == 4 && (norm(vec(y) - y_exact, Inf) < 10 * vscale(f) * eps())   # pass(7)

    # Check operation for array-valued chebfuns.
    f = chebfun(x -> [sin(10 * x), cos(10 * x), exp(x)], [-1, -0.5, 0.5, 1])
    y, x = findmin(f)
    y_exact = [-1 -1 exp(-1)]
    fx = feval(f, vec(x))
    fx = [fx[1, 1] fx[2, 2] fx[3, 3]]
    @test all(abs.(vec(y) - vec(y_exact)) .<= 10 * vscale(f) * eps()) &&
          all(abs.(vec(fx) - vec(y_exact)) .<= 10 * vscale(f) * eps())   # pass(8)

    op = x -> sin(x)^2 + sin(x^2)
    f = chebfun(x -> [op(x), op(x / 2)], [0, 4])
    y, x = findmin(f, "local")
    y_exact = [0 0
               -0.342247088203205 0.070019315123878
               -0.971179645473729 NaN
               0.284846700239241 NaN]
    x_exact = [0 0
               2.220599667639221 4.000000000000000
               3.308480466603983 NaN
               4.000000000000000 NaN]
    fx1 = feval(f, x_exact[:, 1])
    fx2 = feval(f, x_exact[1:2, 2])
    @test size(y) == (4, 2) &&
          all(isnan.(y[3:end, 2])) && all(isnan.(x[3:end, 2]))  # pass(9)
    @test norm(y[:, 1] - y_exact[:, 1], Inf) < 10 * vscale(f) * eps() &&
          norm(y[1:2, 2] - y_exact[1:2, 2], Inf) < 10 * vscale(f) * eps() &&
          norm(fx1[:, 1] - y_exact[:, 1], Inf) < 10 * vscale(f) * eps() &&
          norm(fx2[:, 2] - y_exact[1:2, 2], Inf) < 10 * vscale(f) * eps()   # pass(10)

    # Test min(f, g), where f and g are chebfuns.
    f = chebfun(x -> sin(2 * pi * x), [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun(x -> cos(2 * pi * x), [-1, -0.5, 0, 0.5, 1], pref)
    h = min(f, g)
    h_exact = xs -> min.(sin.(2 * pi .* xs), cos.(2 * pi .* xs))
    @test norm(feval(h, xr) - h_exact(xr), Inf) < 10 * vscale(h) * eps()   # pass(11)

    g = chebfun(x -> exp(2 * pi * im * x), [-1, -0.5, 0, 0.5, 1], pref)
    h = min(f, g)
    h_exact = xs -> cmin.(sin.(2 * pi .* xs), exp.(2 * pi * im .* xs))
    @test norm(feval(h, xr) - h_exact(xr), Inf) < 10 * vscale(h) * eps()   # pass(12)

    # NB:  The call to complex() in this next test is to force MATLAB to do
    # complex-valued comparison where it wants to do real-valued.  This is
    # necessary because g is a complex chebfun, even though one of its columns
    # is real.
    f = chebfun(x -> [sin(2 * pi * x), cos(2 * pi * x)], [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun(x -> [exp(2 * pi * im * x), sin(2 * pi * x)], [-1, -0.5, 0, 0.5, 1], pref)
    h = min(f, g)
    h_exact = xs -> [cmin.(sin.(2 * pi .* xs), exp.(2 * pi * im .* xs)) cmin.(cos.(2 * pi .* xs), complex.(sin.(2 * pi .* xs)))]
    err = feval(h, xr) - h_exact(xr)
    @test norm(vec(err), Inf) < 10 * vscale(h) * eps()          # pass(13)

    # Check 'global' syntax.
    f = chebfun(x -> (x - 0.1)^2 - 1, [-1, -0.5, 0, 0.5, 1], pref)
    y, x = findmin(f, "global")
    @test (abs(y + 1) < 10 * eps() * vscale(f)) &&
          (abs(feval(f, x) + 1) < 10 * eps() * vscale(f))       # pass(14)

    # Check min(f, [], dim).
    f = chebfun(x -> x)
    Q = [f -f]
    tol = vscale(Q) * eps()

    # (MATLAB implicit expansion in y - [-1 -1] is kept with .-)
    y_a = min(Q, nothing, 1)
    err_a = mnorm(y_a .- [-1 -1], Inf)
    y_q = min(cheb2quasi(Q), nothing, 1)
    err_q = mnorm(y_q .- [-1 -1], Inf)
    y_row = min(transpose(Q), nothing, 2)
    err_row = mnorm(y_row .- [-1 -1], Inf)
    @test (err_a < tol) && (err_q < tol) && (err_row < tol)     # pass(15)

    g_a = min(Q, nothing, 2)
    err_a = mnorm(g_a(xr) - -abs.(xr), Inf)
    g_q = min(cheb2quasi(Q), nothing, 2)
    err_q = mnorm(g_q(xr) - -abs.(xr), Inf)
    g_row = min(transpose(Q), nothing, 1)
    err_row = mnorm(g_row(xr) - permutedims(-abs.(xr)), Inf)
    @test (err_a < tol) && (err_q < tol) && (err_row < tol)     # pass(16)

    @test throws_id(() -> min(Q, nothing, 3), "CHEBFUN:CHEBFUN:min:badDim")   # pass(17)

    # Check error condition.
    @test throws_id(() -> max(f, "bad"), "CHEBFUN:CHEBFUN:max:flag")          # pass(18)

    # Ensure minimum of a constant function is returned at the middle of the domain:
    f = chebfun(1)
    y, x = findmin(f)
    @test (y == 1) && (x == 0)                                  # pass(19)

    ## Check min of a CHEBFUN and a scalar:
    f = chebfun(x -> [sin(x), cos(x)])
    h = min(f, 0.75)
    @test mnorm(h([-0.9, 0, 0.9]) - [sin(-0.9) cos(-0.9); 0 0.75; 0.75 cos(0.9)]) <
          3 * eps() * vscale(h)                                 # pass(20)

    ## test on function defined on unbounded domain:

    # Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]

    # A blow-up function:
    op = x -> x * (5 + exp(x^3)) / (dom[2] - x)
    f = chebfun(op, dom, "exps", [0, -1])
    y, x = findmin(f)
    yExact = -Inf
    xExact = dom[2]
    errX = x - xExact
    @test (norm(errX, Inf) < eps() * vscale(f)) && (y == yExact)   # pass(21)
end

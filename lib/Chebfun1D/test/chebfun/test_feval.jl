# Port of tests/chebfun/test_feval.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: vscale, mnorm
using SpecialFunctions: erf

@testset "chebfun/feval" begin
    pref = chebfunpref()
    vs(f) = maximum(vscale(f))   # (MATLAB vscale is the max over the columns)

    # Generate a few random points in [-1 1] to use as test values.
    seedRNG(7681)
    xr = 2 .* rand(1000) .- 1

    # Test empty input.
    f = chebfun(x -> x, pref)
    fx = feval(f, zeros(0, 4))
    @test isequal(size(fx), (0, 4))

    # Test endpoint evaluation.
    pref.splitting = false
    f = chebfun(x -> erf(x), [-1, 1], pref)
    lval1 = feval(f, "left")
    lval2 = feval(f, "start")
    lval3 = feval(f, "-")
    @test (abs(lval1 - erf(-1)) < 10 * eps() * vs(f)) && isequal(lval1, lval2) &&
          isequal(lval1, lval3)
    rval1 = feval(f, "right")
    rval2 = feval(f, "end")
    rval3 = feval(f, "+")
    @test (abs(rval1 - erf(1)) < 10 * eps() * vs(f)) && isequal(rval1, rval2) &&
          isequal(rval1, rval3)

    # Test bogus input for endpoint specification.
    err = try
        feval(f, "???")
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:feval:strInput"

    # Test evaluation with and without left/right limit values.
    pref.splitting = true
    f = chebfun(x -> sign(x), [-1, 1], pref)
    tol = 10 * eps() * vs(f)
    x = [-0.5, 0, 0.5]
    @test norm(feval(f, x) - [-1, 0, 1], Inf) < tol

    leftlim1 = feval(f, x, "left")
    leftlim2 = feval(f, x, "-")
    err1 = norm(leftlim1 - [-1, -1, 1], Inf)
    err2 = norm(leftlim1 - leftlim2, Inf)
    @test err1 < tol && err2 < tol

    rightlim1 = feval(f, x, "right")
    rightlim2 = feval(f, x, "+")
    err1 = norm(rightlim1 - [-1, 1, 1], Inf)
    err2 = norm(rightlim1 - rightlim2, Inf)
    @test err1 < tol && err2 < tol

    # Test bogus input for limit specification string.
    err = try
        feval(f, x, "???")
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:feval:leftRightChar"
    err = try
        feval(f, x, Float64[])
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:feval:leftRight"

    # Spot-check a few functions.
    pref.splitting = false
    f_exact = x -> exp(x) - 1
    f = chebfun(f_exact, [-1, 1], pref)
    x = xr
    @test norm(feval(f, x) - f_exact.(x), Inf) < 10 * eps() * vs(f)

    pref.splitting = true
    f_exact = x -> abs(x) / (1 + x^2)
    f = chebfun(f_exact, [-2, 7], pref)
    x = 4.5 .* xr .+ 2.5
    @test norm(feval(f, x) - f_exact.(x), Inf) < 1e2 * eps() * vs(f)

    pref.splitting = false
    f_exact = x -> cos(1e4 * x)
    f = chebfun(f_exact, [1, 5], pref)
    x = 2 .* xr .+ 3
    @test norm(feval(f, x) - f_exact.(x), Inf) < 1e5 * eps() * vs(f)

    pref.splitting = false
    z = exp(2 * pi * im / 6)
    f_exact = t -> sinh(t * z)
    f = chebfun(f_exact, [-1, 1], pref)
    x = xr
    @test norm(feval(f, x) - f_exact.(x), Inf) < 10 * eps() * vs(f)

    # Check row vector and matrix input.
    pref.splitting = false
    f_exact = x -> cos(x - 0.2)
    f = chebfun(f_exact, [-1, 1], pref)
    x = xr
    err = feval(f, permutedims(x)) - f_exact.(permutedims(x))
    @test isequal(size(err), (1, 1000)) && (norm(vec(err), Inf) < 10 * eps() * vs(f))

    x_mtx = reshape(x, 100, 10)
    err = feval(f, x_mtx) - f_exact.(x_mtx)
    @test isequal(size(err), (100, 10)) && (norm(vec(err), Inf) < 10 * eps() * vs(f))

    x_3mtx = reshape(x, 5, 20, 10)
    err = feval(f, x_3mtx) - f_exact.(x_3mtx)
    @test isequal(size(err), (5, 20, 10)) && (norm(vec(err), Inf) < 10 * eps() * vs(f))

    x_4mtx = reshape(x, 5, 4, 5, 10)
    err = feval(f, x_4mtx) - f_exact.(x_4mtx)
    @test isequal(size(err), (5, 4, 5, 10)) && (norm(vec(err), Inf) < 10 * eps() * vs(f))

    # Check behavior for transposed chebfuns.
    f = transpose(f)
    err = feval(f, x_mtx) - permutedims(f_exact.(x_mtx))
    @test isequal(size(err), (10, 100)) && (norm(vec(err), Inf) < 10 * eps() * vs(f))

    err = feval(f, x_3mtx) - permutedims(f_exact.(x_3mtx), (2, 1, 3))
    @test isequal(size(err), (20, 5, 10)) && (norm(vec(err), Inf) < 10 * eps() * vs(f))

    f = transpose(f)

    # Check evaluation at points just outside the domain.
    x = [(-1 - 1e-6), 1e-6 + 1e-6im, (1 + 1e-6)]
    err = feval(f, permutedims(x)) - f_exact.(permutedims(x))
    @test norm(vec(err), Inf) < 10 * eps() * vs(f)

    # Check operation for array-valued chebfuns.
    pref.splitting = true
    f_exact = x -> hcat(sin.(x), abs.(x), exp.(im .* x))   # (vectorised, as in MATLAB)
    f = chebfun(x -> [sin(x), abs(x), exp(im * x)], Float64[], pref)
    x = xr
    err = feval(f, x) - f_exact(x)
    @test all(maximum(abs.(err), dims = 1) .< 1e2 * eps() * vs(f))

    x_mtx = reshape(x, 100, 10)
    err = feval(f, x_mtx) - f_exact(x_mtx)
    @test isequal(size(err), (100, 30)) && (norm(vec(err), Inf) < 1e2 * eps() * vs(f))

    x_3mtx = reshape(x, 5, 20, 10)
    err = feval(f, x_3mtx) - f_exact(x_3mtx)
    @test isequal(size(err), (5, 60, 10)) && (norm(vec(err), Inf) < 1e2 * eps() * vs(f))

    x_4mtx = reshape(x, 5, 4, 5, 10)
    err = feval(f, x_4mtx) - f_exact(x_4mtx)
    @test isequal(size(err), (5, 12, 5, 10)) && (norm(vec(err), Inf) < 1e2 * eps() * vs(f))

    f.isTransposed = true
    err = feval(f, x_4mtx) - permutedims(f_exact(x_4mtx), (2, 1, 3, 4))
    @test isequal(size(err), (12, 5, 5, 10)) && (norm(vec(err), Inf) < 1e2 * eps() * vs(f))

    err = feval(f, "left") - [sin(-1), 1, exp(-im)]
    @test norm(vec(err), Inf) < 10 * eps() * vs(f)
    err = feval(f, "right") - [sin(1), 1, exp(im)]
    @test norm(vec(err), Inf) < 10 * eps() * vs(f)

    # Test feval(chebfun, location, 'left'/'right'):
    f = chebfun([x -> [x 2x], x -> [3x 4x]], [0, 1, 2])
    @test norm(vec(feval(f, 1, "left") - [1 2]), Inf) < 10 * eps() * vs(f)
    @test norm(vec(feval(f, 1, "right") - [3 4]), Inf) < 10 * eps() * vs(f)

    # Check for dimension mismatch bug when evaluating an array-valued chebfun
    # on a vector which contains breakpoint values, repeated several times.
    f_exact = x -> hcat(sin.(x), cos.(x))
    f = chebfun(x -> [sin(x) cos(x)], [-1, 1])
    x = [-1, 0.5, 1]
    err = feval(f, x) - f_exact(x)
    @test all(maximum(abs.(err), dims = 1) .< 10 * eps() * vs(f))

    #% Test on singular function:
    dom = [-2, 7]

    # Generate a few random points to use as test values.
    seedRNG(6178)
    x = Base.diff(dom)[1] .* rand(100) .+ dom[1]

    pow = -0.5
    op = x -> (x - dom[1])^pow * sin(200 * x)
    f = chebfun(op, dom, "exps", [pow, 0], "splitting", "on")
    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval - vals_exact
    @test norm(err, Inf) < 1e5 * eps() * norm(vals_exact, Inf)

    #% Test for function defined on unbounded domain:

    # Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = Base.diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    op = x -> (1 - exp(-x^2)) / x
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test (norm(err, Inf) < 1e1 * eps() * vs(f)) && (feval(f, Inf) < eps() * vs(f)) &&
          (feval(f, -Inf) < eps() * vs(f))

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2))
    f = chebfun(op, dom, "exps", [2, 2])
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test (norm(err, Inf) < 1e5 * eps() * vs(f)) && (feval(f, Inf) == Inf) &&
          (feval(f, -Inf) == Inf)

    #% Functions on [a inf]:

    # Set the domain:
    dom = [1, Inf]
    domCheck = [1, 1e2]

    # Generate a few random points to use as test values:
    x = Base.diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    op = x -> x * exp(-x)
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = op.(x)
    err = fVals - fExact
    @test (norm(err, Inf) < 1e1 * eps() * vs(f)) && (feval(f, Inf) < 1e2 * eps() * vs(f))

    #% Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = Base.diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    # Array-valued function:
    op = x -> [exp(x) x * exp(x) (1 - exp(x)) / x]
    f = chebfun(op, dom)
    fVals = feval(f, x)
    fExact = reduce(vcat, op.(x))
    err = fVals - fExact
    @test (mnorm(err, Inf) < 1e2 * maximum(eps() * vscale(f))) &&
          all(feval(f, -Inf) .< 1e2 * eps() * vscale(f))
end

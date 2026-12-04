# Port of tests/chebfun/test_complex.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions

@testset "chebfun/complex" begin
    # Get preferences.
    pref = chebfunpref()
    pref.splitting = true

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

    # Generate a few random points in [-1 1] to use as test values.
    Random.seed!(7681)
    xr = 2 .* rand(1000) .- 1

    # Check empty cases.
    f = chebfun(sin, [-1, 1], pref)
    @test isempty(complex(chebfun(), chebfun()))                # pass(1)
    @test isempty(complex(f, chebfun()))                        # pass(2)
    @test isempty(complex(chebfun(), f))                        # pass(3)

    # Check a known result.
    ref = chebfun(cos, [-1, 0, 1], pref)
    imf = chebfun(sin, [-1, 0, 1], pref)
    f = complex(ref, imf)
    f_exact = x -> exp(im * x)
    err = feval(f, xr) - f_exact.(xr)
    @test norm(err, Inf) < 1e2 * vscale(f) * eps()              # pass(4)

    # Check behavior for an array-valued function.
    ref = chebfun(x -> [cos(x), -sin(x)], [-1, 0, 1], pref)
    imf = chebfun(x -> [sin(x), cos(x)], [-1, 0, 1], pref)
    f = complex(ref, imf)
    f_exact = xs -> [exp.(im .* xs) (im .* exp.(im .* xs))]
    err = feval(f, xr) - f_exact(xr)
    @test norm(vec(err), Inf) < 1e2 * vscale(f) * eps()         # pass(5)

    # Check forming from just a single real chebfun.
    @test isequal(ref, complex(ref))                            # pass(6)

    # Check forming from a chebfun and a real scalar.
    alpha = -0.194758928283640

    f = complex(ref, alpha)
    f_exact = xs -> [cos.(xs) (-sin.(xs))] .+ alpha * im
    err = feval(f, xr) - f_exact(xr)
    @test norm(vec(err), Inf) < 10 * vscale(f) * eps()          # pass(7)

    f = complex(alpha, imf)
    f_exact = xs -> alpha .+ im .* [sin.(xs) cos.(xs)]
    err = feval(f, xr) - f_exact(xr)
    @test norm(vec(err), Inf) < 1e2 * vscale(f) * eps()         # pass(8)

    # Check error conditions.
    f = chebfun(sin, [-1, 1])
    g = chebfun(x -> exp(im * x), [-1, 1])

    @test throws_id(() -> complex(g, f), "CHEBFUN:CHEBFUN:complex:AisNotReal")   # pass(9)
    @test throws_id(() -> complex(f, g), "CHEBFUN:CHEBFUN:complex:BisNotReal")   # pass(10)

    ## Test on singular function:
    dom = [-2.0, 7.0]
    pow = -1.64
    f = chebfun(x -> cos(x) * (x - dom[1])^pow, dom, "exps", [pow, 0], "splitting", "on")
    g = chebfun(x -> sin(x) * (x - dom[1])^pow, dom, "exps", [pow, 0], "splitting", "on")
    h = complex(f, g)
    op = x -> exp(im * x) * (x - dom[1])^pow

    # define the checking domain:
    domCheck = [dom[1] + 0.1, dom[2] - 0.1]

    # check values:

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]
    vals_h = feval(h, x)
    vals_exact = op.(x)
    err = vals_h - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)   # pass(11)

    ## Test on function defined on unbounded domain:

    # Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Array-valued function:
    opf = x -> x * exp(x)
    opg = x -> (1 - exp(x)) / x
    oph = x -> x * exp(x) + im * (1 - exp(x)) / x
    f = chebfun(opf, dom)
    g = chebfun(opg, dom)
    h = complex(f, g)
    hVals = feval(h, x)
    hExact = oph.(x)
    err = hVals - hExact
    @test norm(err, Inf) < eps() * vscale(h)                    # pass(12)
end

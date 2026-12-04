# Port of tests/chebfun/test_imag.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions

@testset "chebfun/imag" begin
    # Get preferences.
    pref = chebfunpref()
    pref.splitting = true

    # Generate a few random points in [-1 1] to use as test values.
    Random.seed!(7681)
    xr = 2 .* rand(1000) .- 1

    # Run a few straightforward tests.
    f = chebfun()
    @test isempty(imag(f))                                      # pass(1)

    f = chebfun(x -> exp(im * x) * abs(x - 0.1), [-1, 1], pref)
    imf = imag(f)
    imf_exact = x -> sin(x) * abs(x - 0.1)
    err = feval(imf, xr) - imf_exact.(xr)
    @test isreal(imf) && (norm(vec(err), Inf) < 10 * vscale(imf) * eps())   # pass(2)

    f = chebfun(x -> [exp(im * x) * abs(x - 0.1), im * exp(-im * x) * cos(x)], [-1, 1], pref)
    imf = imag(f)
    imf_exact = xs -> [(sin.(xs) .* abs.(xs .- 0.1)) (cos.(xs) .^ 2)]
    err = feval(imf, xr) - imf_exact(xr)
    @test isreal(imf) && (norm(vec(err), Inf) < 1e2 * vscale(imf) * eps())  # pass(3)

    f = chebfun(x -> im * cos(x) * abs(x - 0.1), [-1, 1], pref)
    imf = real(f)       # (sic: the MATLAB test uses real() here)
    @test iszero(imf)                                           # pass(4)

    ## Test on singular function:
    dom = [-2.0, 7.0]
    pow = -1.64
    f = chebfun(x -> im * (x - dom[1])^pow, dom, "exps", [pow, 0], "splitting", "on")
    @test isequal(imag(f), -1im * f)                            # pass(5)

    ## Test on function defined on unbounded domain:

    # Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Array-valued function:
    op = x -> x * exp(x) + im * (1 - exp(x)) / x
    opg = x -> (1 - exp(x)) / x
    f = chebfun(op, dom)
    g = imag(f)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 3e1 * eps() * vscale(f)              # pass(6)
end

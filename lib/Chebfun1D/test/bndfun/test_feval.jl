# Port of tests/bndfun/test_feval.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, mpower
using Base: get

@testset "bndfun/feval" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    # Set the domain
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values.
    Random.seed!(7681)
    x = (dom[2] - dom[1]) .* rand(1000) .+ dom[1]

    # Spot-check values for a couple of functions.  We can only expect
    # accuracy on the order of the truncation level, so we use this as our
    # criterion.

    f = bndfun(x -> exp(x) - 1, MStruct(domain = dom), pref)
    f_exact = x -> exp(x) - 1
    @test norm(feval(f, x) - f_exact.(x), Inf) < 1e2 * vsm(f) * eps()

    f = bndfun(x -> 1 / (1 + x^2), MStruct(domain = dom), pref)
    f_exact = x -> 1 / (1 + x^2)
    @test norm(feval(f, x) - f_exact.(x), Inf) < 1e2 * vsm(f) * eps()

    f = bndfun(x -> cos(1e4 * x), MStruct(domain = dom), pref)
    f_exact = x -> cos(1e4 * x)
    @test norm(feval(f, x) - f_exact.(x), Inf) < 1e5 * eps()

    z = exp(2 * pi * im / 6)
    f = bndfun(t -> sinh(t * z), MStruct(domain = dom), pref)
    f_exact = t -> sinh(t * z)
    @test norm(feval(f, x) - f_exact.(x), Inf) < 10 * vsm(f) * eps()

    # Check row vector and matrix input.

    xr = permutedims(x)
    err = feval(f, xr) - f_exact.(xr)
    @test (size(err) == (1, 1000)) && (norm(vec(err), Inf) < 10 * vsm(f) * eps())

    x_mtx = reshape(x, 100, 10)
    err = feval(f, x_mtx) - f_exact.(x_mtx)
    @test (size(err) == (100, 10)) && (norm(vec(err), Inf) < 10 * vsm(f) * eps())

    x_3mtx = reshape(x, 10, 10, 10)
    err = feval(f, x_3mtx) - f_exact.(x_3mtx)
    @test (size(err) == (10, 10, 10)) && (norm(vec(err), Inf) < 10 * vsm(f) * eps())

    # Check operation for array-valued bndfun objects.

    f = bndfun(x -> [sin(x), x^2, exp(im * x)], MStruct(domain = dom), pref)
    f_exact = x -> [sin.(x) x .^ 2 exp.(im .* x)]
    err = feval(f, x) - f_exact(x)
    @test all(maximum(abs.(err); dims = 1) .< 10 .* get(f, :vscale) .* eps())

    # Test for evaluating array-valued bndfun objects at matrix arguments if
    # the operation makes sense.

    f = bndfun(x -> [sin(pi * x), cos(pi * x)], MStruct(domain = dom), pref)
    x2 = [-1 0 5; -1.75 0.5 4.75]
    fx = feval(f, x2)
    f_exact = [0 0 0 -1 1 -1
               [1 sqrt(2) 1 1 0 -1] / sqrt(2)]
    @test size(fx) == size(f_exact) && all(abs.(fx - f_exact) .< 1e2 * vsm(f) * eps())

    # Test on singular function:

    pow = -0.5
    op = x -> mpower(x - dom[1], pow) * sin(x)
    pref.blowup = true
    data = MStruct()
    data.domain = dom
    data.exponents = [pow, 0]
    f = bndfun(op, data, pref)
    fval = feval(f, x)
    vals_exact = op.(x)
    err = fval - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)
end

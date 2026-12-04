# Port of tests/chebfun/test_besselj.m
# (Numeric MATLAB besselj(nu, z) is SpecialFunctions besselj; the scaled
# besselj(nu, z, 1) is besseljx(nu, z).)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: normest

@testset "chebfun/besselj" begin
    # Grab some preferences
    pref = chebfunpref()

    # MATLAB's vectorised evaluation of a pointwise op at the points xs: a
    # Vector for a scalar op, an n x m Matrix for an array-valued op.
    function opvals(op, xs)
        local v = map(op, xs)
        if first(v) isa Number
            local T = mapreduce(typeof, promote_type, v)
            return T.(v)
        end
        return permutedims(reduce(hcat, [vec(collect(z)) for z in v]))
    end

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

    # MATLAB: y(x <= 0) = exp(4*pi*1i*x), y(x > 0) = exp(x) (complex array).
    complex_test_fn(x) = x <= 0 ? exp(4 * pi * im * x) : complex(exp(x))

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    xr = 2 .* rand(100) .- 1

    # Arbitrary value to use for nu in the tests.
    # [TODO]:  Use non-integer nu once fractional powers are implemented.
    nu = 2

    f = chebfun(x -> exp(x), [-1, -0.5, 0, 0.5, 1], pref)

    h = besselj(nu, f)
    @test norm(feval(h, xr) - besselj.(nu, exp.(xr)), Inf) <
          10 * eps() * vscale(h)                                # pass(1)

    h2 = besselj(nu, f, 0)
    @test normest(h - h2) < 10 * max(eps() * vscale(h), eps() * vscale(h2))   # pass(2)

    h = besselj(nu, f, 1)
    @test norm(feval(h, xr) - besseljx.(nu, exp.(xr)), Inf) <
          10 * eps() * vscale(h)                                # pass(3)

    # Test for array-valued chebfun.
    f_op = x -> [exp(-x), 1 / (1 + 25 * (x - 0.1)^2)]
    f = chebfun(f_op, [-1, -0.5, 0, 0.5, 1], pref)

    h = besselj(nu, f)
    err = feval(h, xr) - besselj.(nu, opvals(f_op, xr))
    @test norm(vec(err), Inf) < 1e2 * eps() * vscale(h)         # pass(4)

    h2 = besselj(nu, f, 0)
    @test normest(h - h2) < 10 * max(eps() * vscale(h), eps() * vscale(h2))   # pass(5)

    h = besselj(nu, f, 1)
    err = feval(h, xr) - besseljx.(nu, opvals(f_op, xr))
    @test norm(vec(err), Inf) < 1e2 * eps() * vscale(h)         # pass(6)

    ## Test for complex values.
    pref.splitting = true
    f_op = complex_test_fn
    f = chebfun(f_op, [-1, 0, 0.5, 1], pref)

    h = besselj(nu, f, 0, pref)
    @test norm(feval(h, xr) - besselj.(nu, f_op.(xr)), Inf) <
          1e2 * eps() * vscale(h)                               # pass(7)

    # Check for error on nu.
    f = chebfun(x -> x, pref)
    @test throws_id(() -> besselj(1im + 3, f), "CHEBFUN:CHEBFUN:besselj:nu")   # pass(8)

    ## Test support for vector nu.
    nu = [1 2 3]            # API?: vector nu as a MATLAB row (1 x 3 Matrix)
    x = chebfun(x -> x)     # (MATLAB: chebfun('x'))
    f = besselj(nu, x)
    # (MATLAB: g = 0*x; g(:,k) = besselj(nu(k), x) for k = 1:3.)
    g = hcat([besselj(nu[k], x) for k in 1:3]...)
    @test norm(f - g) < 1e2 * eps() * vscale(g)                 # pass(9)
end

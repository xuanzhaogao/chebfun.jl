# Port of tests/chebfun/test_besselh.m
# (Numeric MATLAB besselh(nu, K, z) is SpecialFunctions besselh; the scaled
# besselh(nu, K, z, 1) is besselhx(nu, K, z).)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: normest

@testset "chebfun/besselh" begin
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
    scalar_test_fn(x) = x <= 0 ? exp(4 * pi * im * x) : complex(exp(x))

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    xr = 2 .* rand(100) .- 1

    # Arbitrary value to use for nu in the tests.
    nu = 1.663

    f = chebfun(x -> exp(x), [-1, -0.5, 0, 0.5, 1], pref)

    h = besselh(nu, f)
    @test norm(feval(h, xr) - besselh.(nu, exp.(xr)), Inf) <
          1e2 * eps() * vscale(h)                               # pass(1)

    h2 = besselh(nu, 1, f)
    @test normest(h - h2) < 10 * max(eps() * vscale(h), eps() * vscale(h2))   # pass(2)

    h3 = besselh(nu, 1, f, 0)
    @test normest(h - h3) < 10 * max(eps() * vscale(h), eps() * vscale(h3))   # pass(3)

    h = besselh(nu, 2, f)
    @test norm(feval(h, xr) - besselh.(nu, 2, exp.(xr)), Inf) <
          1e2 * eps() * vscale(h)                               # pass(4)

    h = besselh(nu, 1, f, 1)
    @test norm(feval(h, xr) - besselhx.(nu, 1, exp.(xr)), Inf) <
          1e2 * eps() * vscale(h)                               # pass(5)

    # Test for array-valued chebfun.
    f_op = x -> [exp(-x), 1 / (1 + 25 * (x - 0.1)^2)]
    f = chebfun(f_op, [-1, -0.5, 0, 0.5, 1], pref)

    h = besselh(nu, f)
    err = feval(h, xr) - besselh.(nu, opvals(f_op, xr))
    @test norm(vec(err), Inf) < 1e3 * eps() * vscale(h)         # pass(6)

    h2 = besselh(nu, 1, f)
    @test normest(h - h2) < 10 * max(eps() * vscale(h), eps() * vscale(h2))   # pass(7)

    h3 = besselh(nu, 1, f, 0)
    @test normest(h - h3) < 10 * max(eps() * vscale(h), eps() * vscale(h3))   # pass(8)

    h = besselh(nu, 2, f)
    err = feval(h, xr) - besselh.(nu, 2, opvals(f_op, xr))
    @test norm(vec(err), Inf) < 1e2 * eps() * vscale(h)         # pass(9)

    h = besselh(nu, 1, f, 1)
    err = feval(h, xr) - besselhx.(nu, 1, opvals(f_op, xr))
    @test norm(vec(err), Inf) < 10 * eps() * vscale(h)          # pass(10)

    # Test for complex values.
    pref.splitting = true
    f_op = scalar_test_fn
    f = chebfun(f_op, [-1, 0, 0.5, 1], pref)

    h = besselh(nu, 1, f, 0, pref)
    @test norm(feval(h, xr) - besselh.(nu, 1, f_op.(xr)), Inf) <
          1e2 * eps() * vscale(h)                               # pass(11)

    # Check for error on roots.
    f = chebfun(x -> x, pref)
    @test throws_id(() -> besselh(nu, f), "CHEBFUN:CHEBFUN:besselh:zero")   # pass(12)
end

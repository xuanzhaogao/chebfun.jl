# Port of tests/chebfun/test_besselyk.m
# (Numeric MATLAB bessely/besselk are the SpecialFunctions functions; the
# scaled versions bessely(nu, z, 1) / besselk(nu, z, 1) are besselyx /
# besselkx.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: normest

@testset "chebfun/besselyk" begin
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
    nu = 1.663

    # (chebfun function, numeric function, scaled numeric function, error id)
    cases = ((bessely, bessely, besselyx, "CHEBFUN:CHEBFUN:bessely:zero"),
             (besselk, besselk, besselkx, "CHEBFUN:CHEBFUN:besselk:zero"))

    for (testfn, numfn, numfnx, errid) in cases
        f = chebfun(x -> exp(x), [-1, -0.5, 0, 0.5, 1], pref)

        h = testfn(nu, f)
        @test norm(feval(h, xr) - numfn.(nu, exp.(xr)), Inf) <
              1e2 * eps() * vscale(h)                           # pass(n, 1)

        h2 = testfn(nu, f, 0)
        @test normest(h - h2) < 10 * max(eps() * vscale(h), eps() * vscale(h2))   # pass(n, 2)

        h = testfn(nu, f, 1)
        @test norm(feval(h, xr) - numfnx.(nu, exp.(xr)), Inf) <
              1e2 * eps() * vscale(h)                           # pass(n, 3)

        # Test for array-valued chebfun.
        f_op = x -> [exp(-x), 1 / (1 + 25 * (x - 0.1)^2)]
        f = chebfun(f_op, [-1, -0.5, 0, 0.5, 1], pref)

        h = testfn(nu, f)
        err = feval(h, xr) - numfn.(nu, opvals(f_op, xr))
        @test norm(vec(err), Inf) < 1e3 * eps() * vscale(h)     # pass(n, 4)

        h2 = testfn(nu, f, 0)
        @test normest(h - h2) < 10 * max(eps() * vscale(h), eps() * vscale(h2))   # pass(n, 5)

        h = testfn(nu, f, 1)
        err = feval(h, xr) - numfnx.(nu, opvals(f_op, xr))
        @test norm(vec(err), Inf) < 1e2 * eps() * vscale(h)     # pass(n, 6)

        # Test for complex values.
        pref.splitting = true
        f = chebfun(complex_test_fn, [-1, 0, 0.5, 1], pref)

        h = testfn(nu, f, 0, pref)
        @test norm(feval(h, xr) - numfn.(nu, complex_test_fn.(xr)), Inf) <
              1e2 * eps() * vscale(h)                           # pass(n, 7)

        # Check for error on roots.
        f = chebfun(x -> x, pref)
        @test throws_id(() -> testfn(nu, f), errid)             # pass(n, 8)
    end
end

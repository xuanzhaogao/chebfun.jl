# Port of tests/chebfun/test_ellipj.m
# (MATLAB [sn, cn, dn] = ellipj(...) is `sn, cn, dn = ellipj(...; nargout = 3)`.
# The exact values use MATLAB's built-in numeric ellipj on arrays, which is
# Chebfun's `mellipj(U, M, tol)` returning (sn, cn, dn).)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: ellipj, mellipj

@testset "chebfun/ellipj" begin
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

    # Run one test of chebfun ellipj().  u_op and m_op are functions or scalars
    # used to supply the u and m inputs to ellipj().  xs is a grid of test
    # values in [-1, 1].
    function do_test_ellipj(u_op, m_op, xs, pref)
        local dom = [-1, -0.5, 0, 0.5, 1]

        # Decide if u and m are functions or scalars and convert objects of the
        # former type to chebfuns.
        local u_is_fh = u_op isa Function
        local m_is_fh = m_op isa Function
        local u = u_is_fh ? chebfun(u_op, dom, pref) : u_op
        local m = m_is_fh ? chebfun(m_op, dom, pref) : m_op

        # Call chebfun ellipj().
        local sn, cn, dn
        sn, cn, dn = ellipj(u, m; nargout = 3)

        # Compute the true values.
        local sn_ex, cn_ex, dn_ex
        if u_is_fh && m_is_fh
            sn_ex, cn_ex, dn_ex = mellipj(opvals(u_op, xs), opvals(m_op, xs))
        elseif u_is_fh
            sn_ex, cn_ex, dn_ex = mellipj(opvals(u_op, xs), m)
        elseif m_is_fh
            sn_ex, cn_ex, dn_ex = mellipj(u, opvals(m_op, xs))
        else
            error("Both u and m are scalars.")
        end

        # Compute errors.
        local sn_err = feval(sn, xs) - sn_ex
        local cn_err = feval(cn, xs) - cn_ex
        local dn_err = feval(dn, xs) - dn_ex

        # Check pass condition.
        return norm(vec(sn_err), Inf) < 1e2 * vscale(sn) * eps() &&
               norm(vec(cn_err), Inf) < 1e2 * vscale(cn) * eps() &&
               norm(vec(dn_err), Inf) < 1e2 * vscale(dn) * eps()
    end

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    xr = 2 .* rand(100) .- 1

    # Real chebfun u, double m.
    @test do_test_ellipj(x -> exp(x), 0.6, xr, pref)                         # pass(1)
    @test do_test_ellipj(x -> [exp(x), sin(pi * x)], 0.6, xr, pref)          # pass(2)

    # Real double u, chebfun m.
    @test do_test_ellipj(0.3, x -> 0.99 * abs(x), xr, pref)                  # pass(3)
    @test do_test_ellipj(0.3, x -> 0.05 .+ abs.(0.9 .* [sin(pi * x), cos(pi * x)]),
                         xr, pref)                                           # pass(4)

    # Real chebfun u, chebfun m.
    @test do_test_ellipj(x -> exp(x), x -> 0.99 * abs(x), xr, pref)          # pass(5)
    @test do_test_ellipj(x -> [exp(x), sin(pi * x)],
                         x -> 0.05 .+ abs.(0.9 .* [sin(pi * x), cos(pi * x)]), xr, pref)   # pass(6)

    # TODO:  Test the complex case when chebfun.rdivide() is available.

    # Check 'tol' option.
    u = chebfun(x -> x, [-1, -0.5, 0, 0.5, 1], pref)
    sn, cn, dn = ellipj(u, 0.9, 1e-2; nargout = 3)
    sn_ex, cn_ex, dn_ex = mellipj(xr, 0.9, 1e-2)
    sn_err = feval(sn, xr) - sn_ex
    cn_err = feval(cn, xr) - cn_ex
    dn_err = feval(dn, xr) - dn_ex
    @test norm(vec(sn_err), Inf) < 1e2 * vscale(sn) * eps() &&
          norm(vec(cn_err), Inf) < 1e2 * vscale(cn) * eps() &&
          norm(vec(dn_err), Inf) < 1e2 * vscale(dn) * eps()     # pass(7)
end

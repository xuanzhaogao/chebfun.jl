# Port of tests/misc/test_ratinterp.m
# (Based on the Chebfun v4 test written by Pedro Gonnet, Jul. 2011.)
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: linspace

# Methods owned by other @chebfun groups (calculus: roots, residue, norm;
# arith: power, rdivide, abs, minus).  Tests needing them are marked broken
# until those groups are merged.
# (True only if a method specific to ChebFun exists, not a generic fallback.)
function _hasm(f, types...)
    f isa Symbol && (isdefined(Chebfun, f) || return false; f = getfield(Chebfun, f))
    hasmethod(f, Tuple{types...}) || return false
    return occursin("ChebFun", string(which(f, Tuple{types...}).sig))
end

@testset "misc/ratinterp" begin
    HAS_ROOTS = _hasm(:roots, ChebFun) && _hasm(:roots, ChebFun, String)
    HAS_RESIDUE = _hasm(:residue, ChebFun, ChebFun)
    HAS_ARITH = _hasm(:power, ChebFun, Int) && _hasm(:rdivide, ChebFun, ChebFun)
    HAS_NORM = _hasm(LinearAlgebra.norm, ChebFun, Float64)
    HAS_ABS = _hasm(abs, ChebFun) && _hasm(:minandmax, ChebFun)

    # Create the input function.
    f = x -> (x^4 - 3) / ((x + 0.2) * (x - 2.2))
    dom = [0, 2]
    N = 100

    # Approximate on different point sets using the anonymous function.
    if HAS_RESIDUE
        p, q, r, mu, nu, poles, res = ratinterp(dom, f, 10, 10, nothing, "type0"; nargout = 7)
        @test (mu == 4) && (nu == 2) && (maximum(abs.(sort(real.(poles)) - [-0.2; 2.2])) < 1e-10)
    else
        @test_broken false   # needs calculus: residue(::ChebFun, ::ChebFun)
    end

    for xt in ("type1", "type2", "equi")
        p, q, r, mu, nu = ratinterp(dom, f, 10, 10, nothing, xt; nargout = 5)
        @test (mu == 4) && (nu == 2)
        if HAS_ROOTS
            @test maximum(abs.(sort(real.(roots(q, "all"))) - [-0.2; 2.2])) < 1e-10
        else
            @test_broken false   # needs calculus: roots(::ChebFun, "all")
        end
    end

    # Approximate on different point sets using the chebfun.
    # (Don't type0, since bary does not extend well to the unit circle.)
    if HAS_ARITH
        x = chebfun(x -> x, dom)
        cf = (x .^ 4.0 .- 3) ./ ((x .+ 0.2) .* (x .- 2.2))
        for xt in ("type1", "type2", "equi")
            p, q, r, mu, nu = ratinterp(cf, 10, 10, nothing, xt; nargout = 5)
            @test (mu == 4) && (nu == 2)
            if HAS_ROOTS
                @test maximum(abs.(sort(real.(roots(q, "all"))) - [-0.2; 2.2])) < 1e-10
            else
                @test_broken false   # needs calculus: roots(::ChebFun, "all")
            end
        end
    else
        @test_broken false   # needs arith: power, rdivide of chebfuns
    end

    # Approximate on different point sets using a vector of function values.
    fv = f.(1 .+ exp.(2im * pi * collect(0:N-1) / N))
    p, q, r, mu, nu = ratinterp(dom, fv, 10, 10, N, "type0"; nargout = 5)
    @test (mu == 4) && (nu == 2)
    if HAS_ROOTS
        p, q, r, mu, nu, poles = ratinterp(dom, fv, 10, 10, N, "type0"; nargout = 6)
        @test maximum(abs.(sort(real.(poles)) - [-0.2; 2.2])) < 1e-10
    else
        @test_broken false   # needs calculus: roots(::ChebFun, "all")
    end

    for (pts, xt) in ((chebpts(N, dom, 1), "type1"), (chebpts(N, dom, 2), "type2"),
                      (linspace(0, 2, N), "equi"))
        p, q, r, mu, nu = ratinterp(dom, f.(pts), 10, 10, N, xt; nargout = 5)
        @test (mu == 4) && (nu == 2)
        if HAS_ROOTS
            @test maximum(abs.(sort(real.(roots(q, "all"))) - [-0.2; 2.2])) < 1e-10
        else
            @test_broken false   # needs calculus: roots(::ChebFun, "all")
        end
    end

    # Make sure that the example from the documentation works.
    p, q, r, mu, nu = ratinterp([-1, 1], x -> 1 / (x - 0.2), 10, 10, nothing, "type2"; nargout = 5)
    if HAS_ROOTS
        @test (mu == 0) && (nu == 1) && (abs(roots(q)[1] - 0.2) < 1e-10) && length(roots(q)) == 1
    else
        @test (mu == 0) && (nu == 1)
        @test_broken false   # needs calculus: roots(::ChebFun)
    end

    # Some further tests:
    if HAS_ABS && HAS_ARITH && HAS_NORM
        x = chebfun(x -> x, [1, 3])
        fa = abs(exp(x) - 5)

        p, q, r = ratinterp(fa, 2, 3, nothing, chebpts(6, [1, 3], 2); nargout = 3)
        @test (length(p) == 3) && (length(q) == 4)
        @test norm(fa - p ./ q, Inf) < 0.6
        xx = linspace(1, 3, 300)
        @test maximum(abs.(fa(xx) - r(xx))) < 0.6

        p, q, r = ratinterp(fa, 2, 3, nothing, "type2"; nargout = 3)
        @test norm(fa - p ./ q, Inf) < 0.6
        @test maximum(abs.(fa(xx) - r(xx))) < 0.6
    else
        @test_broken false   # needs arith: abs (with breakpoints), rdivide; calculus: norm
    end

    # Robustness will get rid of the denominator in this scenario.
    f2 = x -> 1 / (x - 1.7)
    if HAS_ROOTS
        p, q, r, mu, nu, pol = ratinterp(f2, 128, 1, nothing, "type0", 1e-14; nargout = 6)
        @test nu == 0
    else
        p, q, r, mu, nu = ratinterp(f2, 128, 1, nothing, "type0", 1e-14; nargout = 5)
        @test nu == 0
    end

    # Check interpolation in arbitrary complex nodes.  (Use roots of unity but
    # don't inform ratinterp().)
    f3 = x -> sin(x) / (x - 0.1)
    zk = exp.(2 * pi * 1im * collect(0:1:31) / 32)
    if HAS_ROOTS
        p, q, r, mu, nu, pol = ratinterp(f3, 30, 1, nothing, zk, 1e-14; nargout = 6)
        @test length(pol) == 1 && abs(pol[1] - 0.1) < 1e-10
    else
        @test_broken false   # needs calculus: roots(::ChebFun, "all")
    end

    # Check that ratinterp accepts a domain input: (#841)
    # (MATLAB domain objects are deprecated in ratinterp; the Julia port only
    # takes a 2-vector, so compare an explicit and the default domain.)
    p1, q1 = ratinterp([-1, 1], exp, 1, 1; nargout = 2)
    p2, q2 = ratinterp(exp, 1, 1; nargout = 2)
    if HAS_NORM && _hasm(:minus, ChebFun, ChebFun)
        @test norm(p1 - p2) == 0 && norm(q1 - q2) == 0
    else
        @test_broken false   # needs calculus: norm(::ChebFun)
    end

    ## Test the examples from the m-file:
    f4 = x -> 1 / (x - 0.2)
    xx = linspace(-1, 1, 20)
    p, q, r = ratinterp([-1, 1], f4, 10, 10, nothing, "type2", 0; nargout = 3)
    err = norm(r(xx) - f4.(xx))
    @test err < 1e-10
    p, q, r = ratinterp([-1, 1], f4, 10, 10, nothing, "type2", 0; nargout = 3)
    err = norm(r(xx) - f4.(xx))
    @test err < 1e-10

    # Check that interpolation in arbitrary points works when the denominator can
    # be reduced to a constant.
    p, q, r = ratinterp(ones(5), 1, 1, nothing, chebpts(5); nargout = 3)
    err = abs(r(1) - 1)
    @test err < 1e-10
end

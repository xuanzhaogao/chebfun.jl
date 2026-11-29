# Port of tests/chebfun/test_trigpade.m
using Chebfun, Test, LinearAlgebra
using Chebfun: linspace

function _hasm_tp(f, types...)
    f isa Symbol && (isdefined(Chebfun, f) || return false; f = getfield(Chebfun, f))
    hasmethod(f, Tuple{types...}) || return false
    return occursin("ChebFun", string(which(f, Tuple{types...}).sig))
end

# Compare 2n+1 coeffs from the middle in periodic chebfuns f and g up to a
# tolerance tol.  (MATLAB f.coeffs: the Fourier coefficients of the single fun.)
function _tp_compare_coeffs(f, g, n, tol)
    c1 = vec(f.funs[1].onefun.coeffs)
    c2 = vec(g.funs[1].onefun.coeffs)

    l1 = div(length(c1) - 1, 2)
    l2 = div(length(c2) - 1, 2)

    # pad with zeros and make them of equal lengths
    if l1 > l2
        c2 = [zeros(l1 - l2); c2; zeros(l1 - l2)]
    else
        c1 = [zeros(l2 - l1); c1; zeros(l2 - l1)]
    end

    if length(c1) != length(c2)
        error("must have same length")
    end

    # test the coefficients
    l = div(length(c1) + 1, 2)
    if n > l - 1
        return norm(c1 - c2, Inf) < tol
    else
        return norm(c1[l-n:l+n] - c2[l-n:l+n], Inf) < tol
    end
end

@testset "chebfun/trigpade" begin
    # Set an error tolerance.
    tol = 1.0e-12

    ## check for emptiness:
    p = trigpade(chebfun())
    @test isempty(p)

    # needs calculus: trigcoeffs, norm; core: simplify; arith: rdivide,
    # real, imag, minus; struct: isPeriodicTech, length.
    HAS_DEPS = _hasm_tp(:trigcoeffs, ChebFun) && _hasm_tp(:isPeriodicTech, ChebFun) &&
               _hasm_tp(:simplify, ChebFun) && _hasm_tp(:rdivide, ChebFun, ChebFun) &&
               _hasm_tp(LinearAlgebra.norm, ChebFun, Float64) && _hasm_tp(imag, ChebFun) &&
               _hasm_tp(:minandmax, ChebFun)   # (norm(f, Inf) uses arith's minandmax)
    if !HAS_DEPS
        @test_broken false   # needs calculus: trigcoeffs, norm; core: simplify; arith: rdivide, imag
    else
        ##
        f = chebfun(t -> sin(pi * t), "trig")
        m = 1
        n = 0
        p, q, r = trigpade(f, m, n; nargout = 3)
        tt = -1 .+ 2 * rand(100)
        @test length(p) <= 2 * m + 1
        @test length(q) <= 2 * n + 1
        @test norm(p ./ q - f, Inf) < tol
        @test norm(f(tt) - r(tt), Inf) < tol
        p, q, r, s, t, u, v = trigpade(f, m, n; nargout = 7)
        @test length(p) <= 2 * m + 1 && length(q) <= 2 * n + 1
        @test length(s) <= 2 * m + 1 && length(t) <= 2 * n + 1
        @test length(u) <= 2 * m + 1 && length(v) <= 2 * n + 1
        @test norm(p ./ q - (s ./ t + u ./ v), Inf) < tol
        @test norm(f(tt) - r(tt), Inf) < tol

        ##
        # Ex 1 p. 381, Baker 1996 Pade Approximant
        h = 1 / 9
        k = 1 / h
        b = 2
        c = 1
        N = 16
        c_p = h .^ collect(1:N)
        c_m = k .^ collect(-N:-1)
        coeffs = [c_m; b + c; c_p]
        f = chebfun(coeffs, "coeffs", "trig")
        m = 1
        n = 2
        p, q = trigpade(f, m, n; nargout = 2)
        # approximation has defect, make sure this is detected:
        @test length(p) == 3
        @test length(q) == 3
        # We should reproduce f:
        r = p ./ q
        @test norm(f - r, Inf) < tol

        ## Check another periodic function
        f = chebfun(t -> exp(sin(pi * t)), "trig")
        m = 8
        n = 8
        p, q, r_h = trigpade(f, m, n; nargout = 3)
        @test norm(f - p ./ q, Inf) < tol
        @test norm(f(tt) - r_h(tt), Inf) < tol

        ## Explicitly test the case when m < n
        f = chebfun(t -> 1 / (1 + sin(pi * (t - 0.8) / 2)^2), "trig")
        m = 0
        n = 1
        p, q = trigpade(f, m, n; nargout = 2)
        @test length(p) == 1
        @test length(q) == 3
        @test norm(f - p ./ q, Inf) < tol

        ## Test another function
        f = chebfun(t -> exp(sin(3 * pi * t) + cos(pi * t)), "trig")
        m = 5
        n = 15
        p, q = trigpade(f, m, n; nargout = 2)
        r = p ./ q
        @test _tp_compare_coeffs(f, r, m + n, tol)

        ## And another function
        fh = x -> (-x + 0.7) / (1 + 0.7) * (x < 0.7) + (x - 0.7) / (1 - 0.7) * (x >= 0.7)
        f = chebfun(fh, 1001, "trig")
        m = 5
        n = 5
        p, q = trigpade(f, m, n; nargout = 2)
        r = p ./ q
        @test _tp_compare_coeffs(f, r, m + n, 100 * tol)
        @test length(p) <= 2 * m + 1
        @test length(q) <= 2 * n + 1

        ## test m < n again
        m = 2
        n = 7
        p, q = trigpade(f, m, n; nargout = 2)
        r = p ./ q
        @test _tp_compare_coeffs(f, r, m + n, 100 * tol)
        @test length(p) <= 2 * m + 1
        @test length(q) <= 2 * n + 1

        ## Ex 1 p. 381, Baker 1996 Pade Approximant
        N = 16
        h = 1 / 9
        k = 1 / h + 1
        b = 2
        c = 1
        c_p = h .^ collect(1:N)
        c_m = k .^ collect(-N:-1)
        c_k = [c_m; b + c; c_p]
        f = chebfun(c_k, "coeffs", "trig")
        m = 1
        n = 2
        p, q = trigpade(f, m, n; nargout = 2)
        r = p ./ q
        @test norm(f - r, Inf) < tol
        # degree of q should be reduced
        @test length(q) == 2 * (n - 1) + 1
        @test length(p) == 2 * m + 1

        ## Test a complex valued function
        f = chebfun(t -> 1im / (1 + 25 * sin(pi * (t + 0.5) / 2)^2) + exp(sin(3 * pi * t) + cos(pi * t)), "trig")
        m = 1
        n = 3
        p, q = trigpade(f, m, n; nargout = 2)
        r = p ./ q
        @test _tp_compare_coeffs(f, r, m + n, tol)
        m = 5
        n = 2
        p, q = trigpade(f, m, n; nargout = 2)
        r = p ./ q
        @test _tp_compare_coeffs(f, r, m + n, tol)
    end
end

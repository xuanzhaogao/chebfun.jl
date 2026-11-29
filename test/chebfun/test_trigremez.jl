# Port of tests/chebfun/test_trigremez.m
using Chebfun, Test, LinearAlgebra, Statistics

function _hasm_tr(f, types...)
    f isa Symbol && (isdefined(Chebfun, f) || return false; f = getfield(Chebfun, f))
    hasmethod(f, Tuple{types...}) || return false
    return occursin("ChebFun", string(which(f, Tuple{types...}).sig))
end

@testset "chebfun/trigremez" begin
    # Set an error tolerance.
    tol = 1.0e-12

    ## check for emptiness:
    p = trigremez(chebfun())
    @test isempty(p)

    # needs calculus: norm, roots(f, "nobreaks"); core: newDomain, splitting;
    # struct: issing, isdelta, isPeriodicTech; arith: rdivide, abs.
    HAS_DEPS = _hasm_tr(LinearAlgebra.norm, ChebFun) && _hasm_tr(:roots, ChebFun, String) &&
               _hasm_tr(:newDomain, ChebFun, Vector{Float64}) && _hasm_tr(:issing, ChebFun) &&
               _hasm_tr(:isdelta, ChebFun) && _hasm_tr(:isPeriodicTech, ChebFun) &&
               _hasm_tr(:minandmax, ChebFun)   # (norm(f, Inf) uses arith's minandmax)
    HAS_SPLIT = isdefined(Chebfun, :chebfun_constructorSplit)
    HAS_ARITH = _hasm_tr(:rdivide, ChebFun, ChebFun) && _hasm_tr(abs, ChebFun)

    if !HAS_DEPS
        @test_broken false   # needs calculus: norm, roots; core: newDomain; struct: issing, isdelta
    else
        ## check for a simple trigfun
        fh = x -> cos(4 * pi * x) + 1
        f = chebfun(fh, [0, 2], "trig")
        n = 1
        p, errMax, status = trigremez(f, n; nargout = 3)
        err = f - p
        @test isPeriodicTech(p) & (length(p) == 2 * n + 1)
        @test norm(abs.(err(status.xk)) .- errMax, Inf) < 100 * tol
        @test norm(p - 1, Inf) < 100 * tol
        n = 4

        ## Pass a non-trig chebfun and reproduce it:
        # (f - p with a non-trig f and a trig p needs arith's mixed-tech
        # arithmetic.)
        if HAS_ARITH
            f = chebfun(f)
            p, errMax, status = trigremez(f, n; nargout = 3)
            err = f - p
            @test isPeriodicTech(p) & (length(p) == 2 * n + 1)
            @test norm(abs.(err(status.xk)) .- errMax, Inf) < 100 * tol
            @test norm(p - f, Inf) < 100 * tol
        else
            @test_broken false   # needs arith: minus of chebtech and trigtech chebfuns
        end

        ## check for a function with a kink:
        if HAS_SPLIT && HAS_ARITH
            a = 1
            b = 5
            s = a + 0.7 * (b - a)
            fh = x -> (s - x) / (s - a) * (x < s) + (x - s) / (b - s) * (x >= s)
            f = chebfun(x -> fh(x), [a, b], "splitting", "on")
            n = 2
            p, errMax, status = trigremez(f, n; nargout = 3)
            # plot these to have fun!
            err = p - f
            xk = status.xk
            @test norm(abs.(err(xk)) .- errMax, Inf) < 100 * tol
        else
            @test_broken false   # needs core: splitting; arith: mixed-tech minus
        end

        ## test for the rational case
        if HAS_ARITH
            m = 2
            n = 2
            x = chebfun(x -> x)
            f = abs(x)
            p, q, r, err, status = trigremez(f, m, n; nargout = 5)
            @test (length(p) == 2 * m + 1) & (length(q) == 2 * n + 1)
            xk = status.xk
            equi_err = f(xk) - r(xk)
            @test std(abs.(equi_err)) < tol
            if equi_err[1] < 0
                equi_err = -equi_err
            end
            @test all(sign.(equi_err[1:2:end]) .== 1)
            @test all(sign.(equi_err[2:2:end]) .== -1)

            ## another test for the rational case
            m = 6
            n = 6
            x = chebfun(x -> x)
            f = exp(sin(pi * x))
            p, q, r, err, status = trigremez(f, m, n; nargout = 5)
            @test norm(f - p ./ q, Inf) < tol
            @test (length(p) == 2 * m + 1) & (length(q) == 2 * n + 1)
        else
            @test_broken false   # needs arith: abs (breakpoints), rdivide
        end
    end
end

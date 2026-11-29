# Port of tests/chebfun/test_norm.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun/norm" begin
    pref = chebfunpref()

    # Check empty case.
    @test norm(chebfun()) == 0

    # Check norms for scalar-valued chebfuns.
    f = chebfun(Any[x -> exp(4 * pi * im * x), exp, exp], [-1, 0, 0.5, 1], pref)
    normf_2 = sqrt(1 + (exp(2) - 1) / 2)
    @test abs(norm(f) - normf_2) < 10 * vscale(f) * eps()
    @test abs(norm(f, 2) - normf_2) < 10 * vscale(f) * eps()
    @test abs(norm(f, "fro") - normf_2) < 10 * vscale(f) * eps()
    # needs arith: abs
    @test_broken begin
        abs(norm(f, 1) - exp(1)) < 10 * vscale(f) * eps()
    end

    # needs arith: conj, findmax
    @test_broken begin
        maxVal, maxLoc = norm(f, Inf; nargout = 2)
        abs(maxVal - exp(1)) < 10 * vscale(f) * eps() &&
            abs(feval(f, maxLoc) - exp(1)) < 10 * vscale(f) * eps()
    end

    # needs arith: conj, findmin
    @test_broken begin
        minVal, minLoc = norm(f, -Inf; nargout = 2)
        abs(minVal - 1) < 10 * vscale(f) * eps() &&
            abs(abs(feval(f, minLoc)) - 1) < 10 * vscale(f) * eps()
    end

    g = chebfun(x -> 1 / (1 + (x - 0.1)^2), [-1, -0.5, 0, 0.5, 1])
    # needs arith: minandmax
    @test_broken begin
        maxVal, maxLoc = norm(g, Inf; nargout = 2)
        abs(maxVal - 1) < 10 * vscale(g) * eps() &&
            abs(feval(g, maxLoc) - 1) < 10 * vscale(g) * eps()
    end

    # Check norms for array-valued chebfuns.
    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1], pref)
    # needs struct: mat2cell; arith: abs
    @test_broken begin
        normVal, col = norm(f, 1; nargout = 2)
        (col == 3) && abs(normVal - (exp(1) - exp(-1))) < 10 * vscale(f) * eps()
    end

    # needs arith: mtimes(::ChebFun, ::Matrix)
    @test_broken begin
        U = chebfun(x -> [(1 + 0 * x), exp(2 * pi * im * x), exp(2 * pi * im * 2 * x)], [0, 1], pref)
        S = diagm([pi, exp(1), 1])
        V = [1/sqrt(2) -1/sqrt(2) 0; 1/sqrt(2) 1/sqrt(2) 0; 0 0 1]
        h = U * S * V'
        abs(norm(h, 2) - pi) < 10 * vscale(h) * eps()
    end

    # needs arith: conj; struct: scalar vscale
    @test_broken abs(norm(f) - 2.372100421113536830) < 10 * vscale(f) * eps()
    # needs arith: conj; struct: scalar vscale
    @test_broken abs(norm(f, "fro") - 2.372100421113536830) < 10 * vscale(f) * eps()

    # needs arith: abs, findmax
    @test_broken begin
        normVal, loc = norm(f, Inf; nargout = 2)
        (loc == 1) && abs(normVal - (exp(1) + sin(1) + cos(1))) < 10 * vscale(f) * eps()
    end

    # needs arith: abs, findmin
    @test_broken begin
        normVal, loc = norm(f, -Inf; nargout = 2)
        (loc == -1) && abs(normVal - (exp(-1) + sin(1) + cos(1))) < 10 * vscale(f) * eps()
    end

    # Check error conditions.
    function errid(fn)
        try
            fn()
            return ""
        catch ME
            return ME isa ChebfunError ? ME.identifier : string(typeof(ME))
        end
    end
    @test errid(() -> norm(g, 1; nargout = 2)) == "CHEBFUN:CHEBFUN:norm:argout"
    @test errid(() -> norm(g, 2; nargout = 2)) == "CHEBFUN:CHEBFUN:norm:argout"
    @test errid(() -> norm(g, 0.4; nargout = 2)) == "CHEBFUN:CHEBFUN:norm:argout"
    @test errid(() -> norm(g, "bad"; nargout = 2)) == "CHEBFUN:CHEBFUN:norm:unknownNorm"
    @test errid(() -> norm(f, 2; nargout = 2)) == "CHEBFUN:CHEBFUN:norm:argout"
    @test errid(() -> norm(f, "fro"; nargout = 2)) == "CHEBFUN:CHEBFUN:norm:argout"
    @test errid(() -> norm(f, "bad"; nargout = 2)) == "CHEBFUN:CHEBFUN:norm:unknownNorm"

    ## Tests for singular functions:
    # p-norm (p = 3) - Tests on power:
    # needs core: splitting
    @test_broken begin
        f = chebfun(x -> sin(50 * x), "splitting", "on")
        p = norm(f, 3)
        p_exact = 0.9484869030456855  # This is obtained using Mathematica.
        err = p - p_exact
        norm(err, Inf) < 1e1 * vscale(f) * eps()
    end

    # Test on finite SINGFUN:
    # 2-norm:
    # needs core: splitting
    @test_broken begin
        f = chebfun(x -> sin(100 * x) * ((x + 1)^0.6), "exps", [0.6, 0], "splitting", "on")
        p2 = norm(f, 2)
        p2_exact = 1.02434346249849423
        norm(p2 - p2_exact, Inf) < 1e1 * vscale(f) * eps()
    end
    # 1-norm:
    # needs core: splitting
    @test_broken begin
        f = chebfun(x -> sin(100 * x) * ((x + 1)^0.6), "exps", [0.6, 0], "splitting", "on")
        p1 = norm(f, 1)
        p1_exact = 1.20927413792339491
        norm(p1 - p1_exact, Inf) < 1e7 * vscale(f) * eps()
    end
    # Inf-norm:
    # needs core: splitting
    @test_broken begin
        f = chebfun(x -> sin(x) * ((1 - x)^0.6), "exps", [0, 0.6], "splitting", "on")
        normF, normLoc = norm(f, Inf; nargout = 2)
        p_exact = [1.275431511911148, -1]
        err = [normF, normLoc] - p_exact
        norm(err, Inf) < 1e1 * vscale(f) * eps()
    end
    # -Inf-norm:
    # needs core: splitting
    @test_broken begin
        f = chebfun(x -> (sin(x + 1.1)) * ((x + 1)^0.8), "exps", [0.8, 0], "splitting", "on")
        normF, normLoc = norm(f, -Inf; nargout = 2)
        p_exact = [0, -1]
        err = [normF, normLoc] - p_exact
        norm(err, Inf) < 1e3 * vscale(f) * eps()
    end

    ## Test for functions defined on unbounded domain:
    dom = [1, Inf]
    # 2-norm and fro-norm:
    # needs struct: cheb2quasi
    @test_broken begin
        op = x -> (1 - exp(-x)) / x
        f = chebfun(op, dom)
        p = norm(f)
        pExact = 0.860548225417173
        abs(p - pExact) < 1e7 * eps() * vscale(f)
    end
    # 1-norm:
    # needs arith: abs
    @test_broken begin
        op = x -> (1 - exp(-x)) / (x^2)
        f = chebfun(op, dom)
        p = norm(f, 1)
        pExact = 0.851504493224078
        abs(p - pExact) < 1e6 * eps() * vscale(f)
    end
    # P-norm (here P = 3):
    op = x -> (1 - exp(-x)) / x
    f = chebfun(op, dom)
    # needs arith: abs, power
    @test_broken begin
        p = norm(f, 3)
        pExact = 0.631964633132246
        abs(p - pExact) < 1e6 * eps() * vscale(f)
    end
    # Inf-norm:
    # needs arith: minandmax
    @test_broken begin
        normF, normLoc = norm(f, Inf; nargout = 2)
        p_exact = [op(1), 1]
        err = [normF, normLoc] - p_exact
        norm(err, Inf) < vscale(f) * eps()
    end
    # -Inf-norm:
    # needs arith: conj, findmin
    @test_broken begin
        f = chebfun(x -> 1 / x, dom)
        normF, normLoc = norm(f, -Inf; nargout = 2)
        (abs(normF) < vscale(f) * eps()) && (normLoc == Inf)
    end

    ## Array-valued function defined on unbounded domain:
    dom = [-Inf, -1]
    # 1-norm:
    # needs core: restrict(::ChebFun); struct: mat2cell; arith: abs
    @test_broken begin
        op = x -> [exp(x), x * exp(x), (1 - exp(x)) / (x^2)]
        f = chebfun(op, dom)
        p = norm(restrict(f, [-1000, -1]), 1)
        pExact = 0.851504493224078
        err = p - pExact
        # The tolerance below is loosen to allow certain spurious roots:
        abs(err) < 1e-2
    end

    ## #578
    # needs struct: cheb2quasi
    @test_broken begin
        # (MATLAB cos(Inf) = NaN; Julia throws a DomainError.)
        f = chebfun(x -> (isfinite(x) ? cos(x) : NaN) / (1e5 + (x - 30)^6), [0, Inf])
        warning_off("CHEBFUN:UNBNDFUN:sum:slowdecay")
        I = norm(f)
        warning_on("CHEBFUN:UNBNDFUN:sum:slowdecay")
        Iexact = 2.4419616835794597e-5
        abs(I - Iexact) < 1e9 * vscale(f) * eps()
    end

    # #920: sum of array-valued chebfun defined on unbounded domain:
    # needs arith: conj; core: get(::ChebFun, "vscale")
    @test_broken begin
        f = chebfun(x -> exp.(-[x, x] .^ 2), [0, Inf])
        I = norm(f)
        I_exact = 1.119515134920248
        norm(I - I_exact, Inf) < 1e1 * eps() * get(f, "vscale")
    end
end

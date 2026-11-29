# Port of tests/chebfun/test_roots.m
using Chebfun, Test, LinearAlgebra, SpecialFunctions
using Chebfun: linspace, numel, mmaximum

@testset "chebfun/roots" begin
    pref = chebfunpref()

    ## Test a Sine function:
    M = 1000
    f = chebfun(x -> sin(M * pi * x), [0, 1], pref)
    exact = collect(linspace(0, 1, M + 1))
    r = roots(f)
    @test length(r) == M + 1 && norm(exact - r, Inf) < 1e2 * eps()

    ## Test a polynomial:
    p = chebfun(x -> (x - 0.1) * (x + 0.9) * x * (x - 0.9) + 1e-14 * x^5)
    exact = roots(p)
    @test length(exact) == 4 && norm(feval(p, exact), Inf) < 1e3 * eps()

    ## No roots should be returned:
    # (MATLAB cells of numbers, {-1, 2}, are Tuples in Julia.)
    # needs core: cell input of numbers (Tuple)
    @test_broken begin
        Fs = chebfun((-1, 2), [-2, 0, 1])
        Fh = chebfun((-1, 0, 1), [-2, -1, 0, 2])
        rs = roots(Fs, "nojump")
        rh = roots(Fh, "nojump", "nozerofun")
        isempty(rs) & isempty(rh)
    end

    # 0 should be returned as a root in each case:
    # needs core: cell input of numbers (Tuple)
    @test_broken begin
        Fs = chebfun((-1, 2), [-2, 0, 1])
        Fh = chebfun((-1, 0, 1), [-2, -1, 0, 2])
        rs = roots(Fs)
        rh = roots(Fh, "nozerofun")
        rs == [0] && numel(rh) == 2 && rh[1] == -1 && rh[2] == 0
    end

    ## Test an array-valued function:
    f = chebfun(x -> [sin(2 * pi * x), sign(x), x^2 - 0.5, 1 + 0 * x], [-1, 0, 1],
                "extrapolate", "on")
    exact = fill(NaN, 5, 4)
    exact[:, 1] = linspace(-1, 1, 5)
    exact[1, [2, 4]] = [0, 1]
    exact[[1, 2], 3] = [-1, 1] ./ sqrt(2)
    r = roots(f)
    @test all(size(r) .== (5, 4)) && mmaximum(abs.(vec(exact) - vec(r))) < 10 * eps()

    # Test a quasimatrix:
    # needs struct: quasimatrix
    @test_broken begin
        f = quasimatrix(x -> [sin(2 * pi * x), sign(x), x^2 - 0.5, 1 + 0 * x], [-1, 0, 1],
                        "extrapolate", "on")
        r = roots(f)
        all(size(r) .== (5, 4)) && mmaximum(abs.(vec(exact) - vec(r))) < 10 * eps()
    end

    ## Test roots of a Bessel function on [0, 100]:
    f = chebfun(x -> besselj(0, x), [0, 100])
    r = roots(f)
    exact = [2.40482555769577276862163, 5.52007811028631064959660,
             8.65372791291101221695437, 11.7915344390142816137431,
             14.9309177084877859477626, 18.0710639679109225431479,
             21.2116366298792589590784, 24.3524715307493027370579,
             27.4934791320402547958773, 30.6346064684319751175496,
             33.7758202135735686842385, 36.9170983536640439797695,
             40.0584257646282392947993, 43.1997917131767303575241,
             46.3411883716618140186858, 49.4826098973978171736028,
             52.6240518411149960292513, 55.7655107550199793116835,
             58.9069839260809421328344, 62.0484691902271698828525,
             65.1899648002068604406360, 68.3314693298567982709923,
             71.4729816035937328250631, 74.6145006437018378838205,
             77.7560256303880550377394, 80.8975558711376278637723,
             84.0390907769381901578795, 87.1806298436411536512617,
             90.3221726372104800557177, 93.4637187819447741711905,
             96.6052679509962687781216, 99.7468198586805964702799]
    @test length(r) == 32 && norm(exact - r, Inf) < 1e2 * hscale(f) * eps()

    ## Test roots of a complex array-valued CHEBFUN:
    f = chebfun(x -> [im * x, x, sin(2 * pi * x)])
    exact = [[0 0; fill(NaN, 4, 2)] linspace(-1, 1, 5)]
    r = roots(f)
    @test all(size(exact) .== (5, 3)) && size(r) == (5, 3) &&
          mmaximum(abs.(vec(exact) - vec(r))) < 1e2 * eps()

    # Test roots of a complex quasimatrix:
    # needs struct: quasimatrix
    @test_broken begin
        f = quasimatrix(x -> [im * x, x, sin(2 * pi * x)])
        r = roots(f)
        size(r) == (5, 3) && mmaximum(abs.(vec(exact) - vec(r))) < 1e2 * eps()
    end

    ## Test on singular function: piecewise smooth chebfun - splitting on.
    dom = [-2, 7]
    pow = -0.5
    op = x -> (x - dom[1])^pow * cos(30 * x)
    # needs core: splitting
    @test_broken begin
        f = chebfun(op, dom, "exps", [pow, 0], "splitting", "on")
        r = roots(f)
        r_exact = (collect(-19:66) .+ 1 / 2) .* pi ./ 30
        err = r - r_exact
        norm(err, Inf) < 1e2 * get(f, "vscale") * eps()
    end

    ## Tests for functions defined on unbounded domain:

    # Functions on [-inf inf]:
    dom = [-Inf, Inf]
    op = x -> (1 - exp(-x^2)) / x
    f = chebfun(op, dom)
    r = roots(f)
    r = r[isfinite.(r)]
    rExact = 0
    err = r .- rExact
    @test norm(err, Inf) < 1e2 * eps() * vscale(f)

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2)) - 2
    f = chebfun(op, dom, "exps", [2, 2])
    r = roots(f)
    rExact = [-1.4962104914103104707, 1.4962104914103104707]
    err = r - rExact
    @test norm(err, Inf) < 1e2 * eps() * vscale(f)

    # Functions on [a inf]:
    dom = [0, Inf]
    # (MATLAB sin(Inf) = NaN; Julia throws a DomainError.)
    op = x -> 0.15 + (isfinite(x) ? sin(10 * x) : NaN) / exp(x)
    f = chebfun(op, dom)
    r = roots(f)
    rExact = [0.33529141416564289113,
              0.60061694515161002799,
              0.98375750309184861332,
              1.2042605667187311146,
              1.6619482204330474390,
              1.7760894757659030239]
    err = r - rExact
    @test norm(err, Inf) < 1e2 * eps() * vscale(f)

    ## Test scale invariance (#911)
    f = chebfun(x -> exp(x))
    r = roots(f - 1)
    @test abs(r[1] - eps()) < 10 * eps() && length(r) == 1
    f = chebfun(x -> exp(1e-50 * x), [-1e50, 1e50])
    r = roots(f - 1)
    @test abs(r[1] - 1e50 * eps()) < 1e51 * eps() && length(r) == 1
    f = chebfun(x -> exp(1e50 * x), [-1e-50, 1e-50])
    r = roots(f - 1)
    @test abs(r[1] - 1e-50 * eps()) < 1e-49 * eps() && length(r) == 1

    ## Test roots with periodic option
    f = chebfun(x -> cos(5 * x) * exp(cos(x)), [-pi, pi], "periodic")
    r = roots(f)
    rExact = collect(-9:2:9) .* pi ./ 10
    err = r - rExact
    @test norm(err, Inf) < 1e2 * eps() * vscale(f)

    f = chebfun(x -> im + cos(5 * x) * exp(cos(x)), [-pi, pi], "periodic")
    r = roots(f)
    @test isempty(r)

    # Check that we don't miss roots for unresolved functions.  (See GitHub
    # issue #1146.)
    # needs core: splitting
    @test_broken begin
        warning_off("CHEBFUN:CHEBFUN:constructor:funNotResolved")
        p = chebfunpref(pref)
        p.splitting = true
        p.splitPrefs.splitMaxLength = 300
        f = chebfun(x -> sin(exp(2 * (tanh(sin(10 * x))))), [0, 10], p)
        warning_on("CHEBFUN:CHEBFUN:constructor:funNotResolved")
        length(roots(f)) == 32
    end
end

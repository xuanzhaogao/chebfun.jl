# Port of tests/chebfun/test_constructor_inputs.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: vscale, linspace, ishappy, warning_off, warning_on

@testset "chebfun/constructor_inputs" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    seedRNG(6178)
    xx = 2 .* rand(100) .- 1

    # Test the vectorise flag:
    ok = try
        chebfun(x -> x^2, pref, "vectorize")
        true
    catch
        false
    end
    @test ok

    # Test the vectorise flag:
    f = chebfun(x -> sin(x), pref, 5)
    @test length(f.funs[1]) == 5

    # Test the 'splitting on' flag.
    f = chebfun(x -> abs(x), "splitting", "on")
    @test length(f.funs) == 2

    # Test the 'extrapolate' flag.
    f = chebfun(x -> sign(x), [0, 1], "extrapolate", "on")
    @test get(f, "ishappy")

    # Test construction from an array of FUN objects:
    f = chebfun(Any[0, 1, 2, 3, 4, 5], [0, 1, 2, 3, 4, 5, 6])
    g = chebfun(f.funs)
    @test length(g.funs) == 6 && all(g.domain .== 0:6)
    # (Julia: a Vector{Any} of numbers is a MATLAB cell array {0, 1, ...}.)
    @test [length(fk) for fk in f.funs] == ones(Int, 6) && feval(f, 2.5) == 2

    # Test array-valued construction from an array of FUN objects:
    f = chebfun([[0 1], [2 3], [4 5]], [0, 1, 2, 3])
    g = chebfun(f.funs)
    @test length(g.funs) == 3 && all(g.domain .== 0:3)

    # Test fixed-length construction:
    f = chebfun(sin, 10)
    @test length(f.funs) == 1 && size(f.funs[1], 1) == 10

    # Test equispaced construction:
    f = chebfun(rand(10, 3), "equi")
    @test length(f.funs) == 1 && size(f.funs[1], 1) > 10

    # Test construction from coefficients.
    f = chebfun([1, 2, 3], "coeffs")
    @test isequal(f.funs[1].onefun.coeffs, reshape([1.0, 2, 3], :, 1))

    # Test 'chebkind' and 'kind' flags.
    f1 = chebfun(x -> x, "chebkind", "1st")
    f3 = chebfun(x -> x, "chebkind", 1)
    @test f1.funs[1].onefun isa ChebTech1 && f3.funs[1].onefun isa ChebTech1

    # Test construction from numeric string.
    f = chebfun("1")
    @test all(feval(f, linspace(-1, 1, 10)) .== 1)

    # Test 'trunc', flag.  (Uses chebcoeffs of the calculus group.)
    @testset "trunc" begin
        f = chebfun(abs, "trunc", 10, "splitting", "on")
        c = get(f, "coeffs")
        @test abs(-4 / 63 / pi - c[9]) < 10 * eps()
    end

    # Test construction from cells of strings:
    f = chebfun(["x", "x-1"], [0, 1, 2])
    @test norm(feval(f, [0.5, 1.5]) .- 0.5) < eps()

    # Test construction from a chebfun:
    x = chebfun("x", [0, 5])
    f = chebfun(x)
    @test all(domain(f) .== [0, 5])
    f = chebfun(x, [0, 2])
    @test all(domain(f) .== [0, 2])

    # Test construction from a piecewise chebfun:
    f = chebfun(chebfun(["x", "x"], [-1, 0, 1]))
    x = [-0.5, 0.5]
    @test length(f.funs) == 1 && norm(feval(f, x) .- x) < eps()

    # Test 'minSamples' flag.
    f_op = x -> -x - x^2 + exp(-(50 * (x - 0.5))^4)
    f1 = chebfun(f_op, "minSamples", 17)
    err1 = norm(feval(f1, xx) .- f_op.(xx), Inf)
    f2 = chebfun(f_op, "minSamples", 33)
    err2 = norm(feval(f2, xx) .- f_op.(xx), Inf)
    @test (err1 > 1e-3) && (err2 < 1e2 * vscale(f2) * eps())

    # Test support for "legacy" preferences.
    f_op = x -> sin(200 * x)
    f = chebfun(f_op, "resampling", "on")
    @test ishappy(f)
    warning_off("CHEBFUN:CHEBFUN:constructor:notResolved")
    f = chebfun(f_op, "maxdegree", 129, "tech", ChebTech2)
    @test !ishappy(f) && (length(f) == 129)
    warning_on("CHEBFUN:CHEBFUN:constructor:notResolved")
    f = chebfun(f_op, "splitting", "on", "splitdegree", 65)
    @test ishappy(f) && all(length(fk) <= 65 for fk in f.funs)
    warning_off("CHEBFUN:CHEBFUN:constructor:funNotResolved")
    f = chebfun(f_op, "splitting", "on", "splitLength", 65, "splitMaxLength", 200)
    @test !ishappy(f) && (length(f) <= 65 * 4)
    warning_on("CHEBFUN:CHEBFUN:constructor:funNotResolved")

    # Test construction with a mixture of preference object and keyword
    # inputs.
    p = chebfunpref(pref)
    p.tech = ChebTech1
    f = chebfun(x -> 1 / x, [0, 1], "exps", [-1, 0], p)
    @test get(f, "ishappy") && f.funs[1].onefun.smoothPart isa ChebTech1
    f = chebfun(x -> 1 / x, [0, 1], p, "exps", [-1, 0])
    @test get(f, "ishappy") && f.funs[1].onefun.smoothPart isa ChebTech1

    p = MStruct()
    p.tech = ChebTech1
    f = chebfun(x -> 1 / x, [0, 1], "exps", [-1, 0], p)
    @test get(f, "ishappy") && f.funs[1].onefun.smoothPart isa ChebTech1
    f = chebfun(x -> 1 / x, [0, 1], p, "exps", [-1, 0])
    @test get(f, "ishappy") && f.funs[1].onefun.smoothPart isa ChebTech1

    # Test the vectorise flag on an array-valued function:
    ok = try
        chebfun(x -> [x^2 sin(x) * cos(x)], pref, "vectorize")
        true
    catch
        false
    end
    @test ok

    # Test the 'eps' preference.
    f = chebfun(sin)
    g = chebfun(sin, "eps", 1e-6)
    @test length(g) < length(f)

    # Test the use of 'coeffs' and 'chebkind' simultaneously.
    c = collect(1.0:5.0)
    err = try
        chebfun(c, "coeffs", "chebkind", 1)
        nothing
    catch ME
        ME
    end
    @test lowercase(err.message) ==
          lowercase(" 'coeffs' and 'chebkind' should not be specified simultaneously.")
    err = try
        chebfun(c, "chebkind", 2, "coeffs")
        nothing
    catch ME
        ME
    end
    @test lowercase(err.message) ==
          lowercase(" 'coeffs' and 'chebkind' should not be specified simultaneously.")

    # Test construction from a chebfun row (transposed chebfun). The result
    # should be a chebfun column (not transposed).
    f = chebfun(x -> cos(pi * x))'
    g = chebfun(f)
    @test g.isTransposed == false
end

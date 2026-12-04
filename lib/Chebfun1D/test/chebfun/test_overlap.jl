# Port of tests/chebfun/test_overlap.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: vscale, linspace, mpower, munique

@testset "chebfun/overlap" begin
    pref = chebfunpref()

    # (The MATLAB test does not seed the random number generator; we do, to
    # make the checks reproducible.)
    seedRNG(6178)

    # Test empty input.
    f = chebfun()
    g = chebfun()
    f2, g2 = overlap(f, g)
    @test isempty(f2) && isempty(g2)

    # Check behavior for input chebfuns with differing domains.
    f = chebfun(sin, [-1, -0.5, 0, 1], pref)
    g = chebfun(sin, [-2, 0, 0.5, 2], pref)
    err = try
        overlap(f, g)
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:overlap:domains"

    # Check behavior in the basic case.
    f = chebfun(sin, [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun(sin, [-1, 0, 0.5, 1], pref)
    f2, g2 = overlap(f, g)
    xx = linspace(-1, 1, 100)
    @test isequal(f2.domain, g2.domain) &&
          norm(feval(f, xx) - feval(f2, xx), Inf) < 10 * eps() * vscale(f) &&
          norm(feval(g, xx) - feval(g2, xx), Inf) < 10 * eps() * vscale(g)

    # [TODO]: Are these the same tests as above?
    # Check correct behavior for higher-order impulses.
    f2, g2 = overlap(f, g)
    @test isequal(f2.domain, g2.domain) &&
          norm(feval(f, xx) - feval(f2, xx), Inf) < 10 * eps() * vscale(f) &&
          norm(feval(g, xx) - feval(g2, xx), Inf) < 10 * eps() * vscale(g)

    g2, f2 = overlap(g, f)
    @test isequal(f2.domain, g2.domain) &&
          norm(feval(f, xx) - feval(f2, xx), Inf) < 10 * eps() * vscale(f) &&
          norm(feval(g, xx) - feval(g2, xx), Inf) < 10 * eps() * vscale(g)

    #% Test on singular function: piecewise smooth chebfun - splitting on.

    # define the domain:
    dom = [-2, 7]
    domCheck = [dom[1] + 0.1, dom[2] - 0.1]

    # Generate a few random points to use as test values:
    x = Base.diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    pow1 = -0.3
    pow2 = -0.5
    # (complex for x < 7, as in MATLAB: mpower)
    op1 = x -> mpower(x - dom[2], pow1) * sin(100 * x)
    op2 = x -> mpower(x - dom[2], pow2) * cos(300 * x)
    f = chebfun(op1, dom, "exps", [0, pow1], "splitting", "on")
    g = chebfun(op2, dom, "exps", [0, pow2], "splitting", "on")
    fout, gout = overlap(f, g)
    vals_fout = feval(fout, x)
    vals_gout = feval(gout, x)
    vals_f = op1.(x)
    vals_g = op2.(x)
    @test all(fout.domain .== gout.domain)
    @test all(fout.domain .== munique([f.domain; g.domain]))
    @test norm(vals_fout - vals_f, Inf) < 1e4 * eps() * norm(vals_fout, Inf)
    @test norm(vals_gout - vals_g, Inf) < 1e3 * eps() * norm(vals_gout, Inf)

    #% Test for function defined on unbounded domain:

    # Function defined on [0 Inf]:

    # Specify the domain:
    dom = [0, Inf]
    domCheck = [0, 100]

    # Generate a few random points to use as test values:
    x = Base.diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    # A decaying function:
    # (MATLAB's sin(Inf) is NaN; Julia's throws a DomainError.)
    msin(x) = isinf(x) ? NaN : sin(x)
    opf = x -> 0.75 + msin(10 * x) / exp(x)
    f = chebfun(opf, dom, "splitting", "on")

    # Blow-up function:
    opg = x -> x * (5 + exp(-x^3)) / (x - dom[1])
    g = chebfun(opg, dom, "exps", [-1, 0])

    fout, gout = overlap(f, g)

    vals_fout = feval(fout, x)
    vals_gout = feval(gout, x)
    vals_f = opf.(x)
    vals_g = opg.(x)
    @test all(fout.domain .== gout.domain)
    @test all(fout.domain .== munique([f.domain; g.domain]))
    @test norm(vals_fout - vals_f, Inf) < 1e6 * eps() * norm(vals_fout, Inf)
    @test norm(vals_gout - vals_g, Inf) < 1e3 * eps() * norm(vals_gout, Inf)
end

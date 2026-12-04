# Port of tests/chebfun/test_cov.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Statistics

@testset "chebfun/cov" begin
    pref = chebfunpref()

    # Check empty case.
    @test isnan(cov(chebfun()))

    # Check cov() for a single chebfun argument.
    f = chebfun(Any[x -> exp(4 * pi * im * x), exp, exp], [-1, 0, 0.5, 1], pref)
    @test isequal(cov(f), var(f))
    @test begin
        ft = transpose(f)
        isequal(cov(ft), var(ft))
    end

    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1], pref)
    css = (1 - sin(2) / 2) / 2
    csc = 0
    cse = (sin(1) + cos(1) + exp(2) * (sin(1) - cos(1))) / (4 * exp(1))
    ccc = ((1 + sin(1) * cos(1)) / 2 - sin(1)^2)
    cce = (sin(1) - cos(1) + exp(2) * (sin(1) + cos(1))) / (4 * exp(1)) -
          sin(1) * (exp(1) - exp(-1)) / 2
    cee = (1 - exp(-2)) / 2
    covf_exact = [css csc cse
                  csc ccc cce
                  cse cce cee]
    @test begin
        covf = cov(f)
        norm(vec(covf) - vec(covf_exact)) < 10 * vscale(f) * eps()
    end

    @test begin
        ft = transpose(f)
        covft = cov(ft)
        covft_exact = transpose(covf_exact)
        norm(vec(covft) - vec(covft_exact)) < 10 * vscale(ft) * eps()
    end

    # Check cov() for two chebfun arguments.
    @test begin
        covff = cov(f, f)
        norm(vec(covff) - vec(covf_exact)) < 10 * vscale(f) * eps()
    end

    f = chebfun(x -> [x, sin(x)], pref)
    g = chebfun(x -> [exp(x), exp(2 * pi * im * x)], [-1, -0.5, 0, 0.5, 1], pref)
    covfg_exact = [1/exp(1) -1/(2 * pi * im); cse -2*pi*im*sin(1)/(1 - 4 * pi^2)]
    @test begin
        covfg = cov(f, g)
        norm(vec(covfg) - vec(covfg_exact)) < 10 * max(vscale(f) * eps(), vscale(g) * eps())
    end

    @test begin
        ft = transpose(f)
        gt = transpose(g)
        covfgt_exact = transpose(covfg_exact)
        covfgt = cov(ft, gt)
        norm(vec(covfgt) - vec(covfgt_exact)) < 10 * max(vscale(f) * eps(), vscale(g) * eps())
    end

    # Check error conditions.
    f = chebfun(sin, pref)
    g = chebfun(x -> [sin(x), cos(x)], pref)
    err = try
        cov(f, g); nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:cov:size"
    err = try
        cov(f, g, 1); nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:cov:nargin"
end

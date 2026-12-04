# Port of tests/singfun/test_singfun_constructor.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct
using Chebfun1D: smoothfun_constructor
include(joinpath(@__DIR__, "matlab_rand.jl"))

@testset "singfun/singfun_constructor" begin
    pref = chebfunpref()

    # Select some random points as sample points in [-1, 1]:
    # (MATLAB: seedRNG(7890); x = sort(-1 + 2*rand(1, 100)).)
    x = sort(-1 .+ 2 .* SINGFUN_MATLAB_RAND[7890][1:100])

    # Some arbitrary values to use for exponents.
    a = 0.338745372057174
    b = 0.561224728136042
    a_int = 2
    b_int = 5

    ## Test calling syntax when the user provides exponents

    # Negative fractional exponents
    fh = x -> sin(x) / ((1 + x)^a * (1 - x)^b)
    data = MStruct()
    data.exponents = [-a, -b]
    f = singfun(fh, data, pref)
    data.exponents = [-a, -b]
    data.singType = ["sing", "sing"]
    g = singfun(fh, data, pref)
    @test isequal(f, g)
    @test !any(f.exponents .+ [a, b] .!= 0)
    @test !any(g.exponents .+ [a, b] .!= 0)
    @test norm(fh.(x) - feval(f, x), Inf) < 1e2 * eps()

    # Positive fractional exponents
    fh = x -> sin(x) * (1 + x)^a * (1 - x)^b
    data = MStruct()
    data.exponents = [a, b]
    f = singfun(fh, data, pref)
    data.exponents = [a, b]
    data.singType = ["root", "root"]
    g = singfun(fh, data, pref)
    @test isequal(f, g)
    @test !any(f.exponents .- [a, b] .!= 0)
    @test !any(g.exponents .- [a, b] .!= 0)
    @test norm(fh.(x) - feval(f, x), Inf) < 1e1 * eps()

    # Negative integer exponents
    fh = x -> exp(x) / ((1 + x)^a_int * (1 - x)^b_int)
    data = MStruct()
    data.exponents = [-a_int, -b_int]
    f = singfun(fh, data, pref)
    data.exponents = [-a_int, -b_int]
    data.singType = ["pole", "pole"]
    g = singfun(fh, data, pref)
    @test isequal(f, g)
    @test !any(f.exponents .+ [a_int, b_int] .!= 0)
    @test !any(g.exponents .+ [a_int, b_int] .!= 0)
    # don't check near end-points
    xx = x[20:80]
    @test norm(fh.(xx) - feval(f, xx), Inf) < 1e2 * eps()

    ## Test syntax and construction when the user doesn't provide exponents

    # Negative fractional exponents
    fh = x -> exp(sin(x)) / ((1 + x)^a * (1 - x)^b)
    f = singfun(fh)
    @test norm(f.exponents .+ [a, b], Inf) < pref.blowupPrefs.exponentTol
    @test norm(fh.(x) - feval(f, x), Inf) < 1e5 * eps()

    # Positive fractional exponents
    fh = x -> sin(exp(cos(x))) * (1 + x)^a * (1 - x)^b
    f = singfun(fh)
    @test norm(f.exponents .- [a, b], Inf) < pref.blowupPrefs.exponentTol
    @test norm(fh.(x) - feval(f, x), Inf) < 1e4 * eps()

    # Negative integer exponents
    fh = x -> exp(sin(x^2)) / ((1 + x)^a_int * (1 - x)^b_int)
    f = singfun(fh)
    @test norm(f.exponents .+ [a_int, b_int], Inf) < pref.blowupPrefs.exponentTol
    xx = x[20:80]
    @test norm(fh.(xx) - feval(f, xx), Inf) < 1e3 * eps()

    ## Construction with smoothfuns:
    f = smoothfun_constructor(x -> sin(x))
    s = singfun(f)
    @test iszero(f - s.smoothPart)
    data = MStruct()
    data.exponents = [-1.5, -1]
    data.singType = ["sing", "sing"]
    s = singfun(f, data, pref)
    @test iszero(f - s.smoothPart)
    @test norm(s.exponents - [-1.5, -1], Inf) < pref.blowupPrefs.exponentTol

    ## Construction from double:
    f = singfun(42)
    @test iszero(f - 42)
    data = MStruct()
    data.exponents = [1.5, 1]
    data.singType = ["sing", "sing"]
    f = singfun(42, data, pref)
    g = singfun(x -> 42 + 0 * x)
    g.exponents = [1.5, 1]
    @test iszero(f - g)
    @test norm(s.exponents - [-1.5, -1], Inf) < pref.blowupPrefs.exponentTol
end

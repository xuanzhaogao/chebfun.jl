# Port of tests/unbndfun/test_innerProduct.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, innerProduct, warning_off, warning_on
using Base: get
using Chebfun1D: unbndfun

@testset "unbndfun/innerProduct" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))
    s = x -> x isa AbstractArray ? x[1] : x      # 1x1 result -> scalar

    singPref = copy(pref)
    singPref.blowup = true

    # Seed for random number:
    Random.seed!(6178)

    ## Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]

    opf = x -> 2 - exp(-x^2)
    opg = x -> exp(-x^2)
    f = unbndfun(opf, MStruct(domain = dom))
    g = unbndfun(opg, MStruct(domain = dom))

    I = s(innerProduct(f, g))
    IExact = (sqrt(pi) * (4 - sqrt(2))) / 2
    err = abs(I - IExact)
    @test err < 2e7 * max(eps() * vsm(f), eps() * vsm(g))

    ## Functions on [a inf]:

    # Set the domain:
    dom = [1.0, Inf]

    opf = x -> x
    opg = x -> exp(-x)
    pref = chebfunpref()
    f = unbndfun(opf, MStruct(domain = dom, exponents = [0, 1]), pref)
    g = unbndfun(opg, MStruct(domain = dom))
    warning_off("CHEBFUN:UNBNDFUN:sum:slowDecay")
    I = s(innerProduct(f, g))
    warning_on("CHEBFUN:UNBNDFUN:sum:slowDecay")
    IExact = 2 * exp(-1)
    err = abs(I - IExact)
    @test err < 2e8 * max(eps() * vsm(f), eps() * vsm(g))

    ## Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]

    opf = x -> 1 / x
    opg = x -> 2 / x
    f = unbndfun(opf, MStruct(domain = dom))
    g = unbndfun(opg, MStruct(domain = dom))
    I = s(innerProduct(f, g))
    IExact = 2 / (3 * pi)
    err = abs(I - IExact)
    @test err < 1e5 * eps() * vsm(f)
end

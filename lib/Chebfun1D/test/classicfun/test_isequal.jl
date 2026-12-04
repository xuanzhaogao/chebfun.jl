# Port of tests/classicfun/test_isequal.m
using ChebfunCore, Chebfun1D, Test
using ChebfunCore: MStruct, mpower
using Chebfun1D: unbndfun

@testset "classicfun/isequal" begin
    pref = chebfunpref()

    singPref = copy(pref)
    singPref.blowup = true

    # Set a domain for BNDFUN.
    data = MStruct(domain = [-2.0, 7.0])

    # Run a few basic tests for BNDFUN.
    f = bndfun(x -> sin(x), data, pref)
    g = f
    @test isequal(f, g) && isequal(g, f)

    g = bndfun(x -> cos(x), data, pref)
    @test !isequal(f, g)

    g = bndfun(x -> [sin(x), cos(x)], data, pref)
    @test !isequal(f, g)

    f = g
    @test isequal(f, g)

    g = bndfun(x -> [sin(x), exp(x)], data, pref)
    @test !isequal(f, g)

    # Test on singular BNDFUN.
    pow1 = -0.5
    pow2 = -0.6
    op1 = x -> mpower(x - data.domain[2], pow1) * sin(x)
    op2 = x -> mpower(x - data.domain[2], pow2) * (cos(x)^2 + 1)
    f = bndfun(op1, MStruct(domain = data.domain, exponents = [0, pow1]), pref)
    g = bndfun(op2, MStruct(domain = data.domain, exponents = [0, pow2]), pref)
    @test !isequal(f, g)

    ## Tests for UNBNDFUN:

    # Functions on [-inf inf]:

    # Set the domain:
    data.domain = [-Inf, Inf]

    op = x -> (1 - exp(-x^2)) / x
    f = unbndfun(op, data)
    @test isequal(f, f)

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2))
    g = unbndfun(op, MStruct(domain = data.domain, exponents = [2, 2]), singPref)
    @test !isequal(f, g)
    @test !isequal(g, f)

    ## Functions on [-inf b]:

    # Set the domain:
    data.domain = [-Inf, -3 * pi]

    # Array-valued function:
    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    f = unbndfun(op, data)
    @test isequal(f, f)
end

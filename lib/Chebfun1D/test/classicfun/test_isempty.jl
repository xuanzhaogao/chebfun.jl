# Port of tests/classicfun/test_isempty.m
using ChebfunCore, Chebfun1D, Test
using ChebfunCore: MStruct
using Chebfun1D: unbndfun

@testset "classicfun/isempty" begin
    pref = chebfunpref()

    singPref = copy(pref)
    singPref.blowup = true

    # Set a domain for BNDFUN.
    data = MStruct(domain = [-2.0, 7.0])

    # Test an empty BNDFUN:
    f = bndfun()
    @test isempty(f)

    # Test an non-empty BNDFUN:
    f = bndfun(sin, data)
    @test !isempty(f)

    # Test an non-empty array-valued BNDFUN:
    f = bndfun(x -> [sin(x), cos(x)], data)
    @test !isempty(f)

    # Test an array of BNDFUN objects (MATLAB [f, g] is horzcat):
    f = [bndfun(sin, data) bndfun(sin, data)]
    @test !isempty(f)

    ## Tests for UNBNDFUN:

    # Functions on [-inf inf]:

    # Set the domain:
    data.domain = [-Inf, Inf]

    op = x -> (1 - exp(-x^2)) / x
    f = unbndfun(op, data)
    @test !isempty(f)

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2))
    f = unbndfun(op, MStruct(domain = data.domain, exponents = [2, 2]), singPref)
    @test !isempty(f)

    ## Functions on [-inf b]:

    # Set the domain:
    data.domain = [-Inf, -3 * pi]

    # Array-valued function:
    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    f = unbndfun(op, data)
    @test !isempty(f)
end

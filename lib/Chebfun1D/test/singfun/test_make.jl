# Port of tests/singfun/test_make.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, make

@testset "singfun/make" begin
    pref = chebfunpref()

    # tests on different calling sequences:

    # Providing only the function handle:
    a = rand()
    b = rand()
    fh = x -> sin(x) / ((1 + x)^a * (1 - x)^b)
    f = singfun(fh)
    g = make(f, fh)
    @test isequal(f, g)

    # function handle and orders of singularities:
    a = rand()
    b = rand()
    fh = x -> sin(x) * (1 + x)^a * (1 - x)^b
    data = MStruct()
    data.exponents = [a, b]
    f = singfun(fh, data)
    data.exponents = [a, b]
    g = make(f, fh, data)
    @test isequal(f, g)

    # function handle and types of singularities:
    a = ceil(10 * rand())
    b = ceil(10 * rand())
    fh = x -> exp(x) / ((1 + x)^a * (1 - x)^b)
    data.exponents = Float64[]
    data.singType = ["pole", "pole"]
    f = singfun(fh, data, pref)
    data.exponents = Float64[]
    data.singType = ["pole", "pole"]
    g = make(f, fh, data, pref)
    @test isequal(f, g)

    # function handle, orders of singularities, and preference:
    a = rand()
    b = rand()
    fh = x -> exp(sin(x)) / ((1 + x)^a * (1 - x)^b)
    data = MStruct()
    data.exponents = [-a, -b]
    f = singfun(fh, data, pref)
    data.exponents = [-a, -b]
    g = make(f, fh, data, pref)
    @test isequal(f, g)

    # function handle, types of singularities, and preference:
    a = rand()
    b = rand()
    fh = x -> sin(exp(cos(x))) * (1 + x)^a * (1 - x)^b
    data.exponents = Float64[]
    data.singType = ["root", "root"]
    f = singfun(fh, data, pref)
    data.exponents = Float64[]
    data.singType = ["root", "root"]
    g = make(f, fh, data, pref)
    @test isequal(f, g)

    # all arguments are passed:
    a = ceil(5 * rand())
    b = ceil(5 * rand())
    fh = x -> exp(sin(x^2)) / ((1 + x)^a * (1 - x)^b)
    data.exponents = [-a, -b]
    data.singType = ["pole", "pole"]
    f = singfun(fh, data, pref)
    data.exponents = [-a, -b]
    data.singType = ["pole", "pole"]
    g = make(f, fh, data, pref)
    @test isequal(f, g)
end

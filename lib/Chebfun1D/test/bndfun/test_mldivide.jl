# Port of tests/bndfun/test_mldivide.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval
using Base: get

@testset "bndfun/mldivide" begin
    pref = chebfunpref()

    # Set a tolerance.  (pref.chebfuneps does not matter here.)
    tol = 10 * eps()

    # Set the domain
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    # Basic correctness checks.

    # We get a known exact solution in this case.
    f = bndfun(x -> sin(x), MStruct(domain = dom), pref)
    g = f \ f
    err = f - g * f
    @test all(abs.(g .- 1) .< tol)
    @test maximum(abs.(feval(err, x))) < tol

    # Same here.
    f = bndfun(x -> [sin(x), cos(x)], MStruct(domain = dom), pref)
    g = bndfun(x -> sin(x + pi / 4), MStruct(domain = dom), pref)
    h = f \ g
    err = g - f * h
    @test maximum(abs.(h - [1 / sqrt(2); 1 / sqrt(2)])) < tol
    @test maximum(abs.(feval(err, x))) < tol

    # A known least-squares solution.
    f = bndfun(x -> [1.0, x, x^2, x^3], MStruct(domain = dom), pref)
    g = bndfun(x -> x^4 + x^3 + x + 1, MStruct(domain = dom), pref)
    xs = f \ g
    @test maximum(abs.(xs - [2469 / 70; -163 / 7; -141 / 7; 11])) < 1000 * tol

    # Check error conditions.

    # mldivide doesn't work between a BNDFUN and a non-BNDFUN.
    id = try
        f = bndfun(x -> [sin(x), cos(x), exp(x)], MStruct(domain = dom), pref)
        f \ 2
        ""
    catch ME
        ME isa ChebfunError ? ME.identifier : ""
    end
    @test id == "CHEBFUN:BNDFUN:mldivide:bndfunMldivideUnknown"
end

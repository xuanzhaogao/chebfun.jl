# Port of tests/singfun/test_feval.m
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: MStruct

@testset "singfun/feval" begin
    pref = chebfunpref()

    # Generate a few random points to use as test values.
    Random.seed!(786)
    x = -1 .+ 2 .* rand(100)

    # Check feval on empty set of points
    data = MStruct()
    data.exponents = [0, 0]
    data.singType = ["none", "none"]
    f = singfun(x -> x, data, pref)
    @test isempty(feval(f, Float64[]))

    # Check feval on a SINGFUN without exponents
    fh = x -> sin(cos(10 * x^2))
    data.exponents = [0, 0]
    data.singType = ["none", "none"]
    f = singfun(fh, data, pref)
    @test norm(feval(f, x) - fh.(x), Inf) < 1e1 * eps()

    # Check feval on a SINGFUN with negative exponents
    a = 1 + rand()
    b = 1 + rand()
    fh = x -> sin(cos(10 * x^2)) / ((1 + x)^a * (1 - x)^b)
    data.exponents = [-a, -b]
    data.singType = ["sing", "sing"]
    f = singfun(fh, data, pref)
    err = norm(feval(f, x) - fh.(x), Inf)
    tol = 2e3 * eps()
    @test err < tol

    # Check feval on a SINGFUN with positive exponents
    a = rand()
    b = rand()
    fh = x -> sin(cos(10 * x^2)) * (1 + x)^a * (1 - x)^b
    data.exponents = [a, b]
    data.singType = ["root", "root"]
    f = singfun(fh, data, pref)
    @test norm(feval(f, x) - fh.(x), Inf) < 1e1 * eps()
end

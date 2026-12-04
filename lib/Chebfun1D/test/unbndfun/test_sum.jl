# Port of tests/unbndfun/test_sum.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval
using Base: get
using Chebfun1D: unbndfun

@testset "unbndfun/sum" begin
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

    op = x -> exp(-x^2)
    f = unbndfun(op, MStruct(domain = dom))
    I = s(sum(f))
    IExact = sqrt(pi)
    err = abs(I - IExact)
    tol = 1e4 * eps() * vsm(f)
    @test err < tol

    op = x -> x^2 * exp(-x^2)
    f = unbndfun(op, MStruct(domain = dom))
    I = s(sum(f))
    IExact = sqrt(pi) / 2
    err = abs(I - IExact)
    tol = 1e6 * eps() * vsm(f)
    @test err < tol

    op = x -> (1 - exp(-x^2)) / x^2
    f = unbndfun(op, MStruct(domain = dom))
    I = s(sum(f))
    IExact = 2 * sqrt(pi)
    err = abs(I - IExact)
    tol = 1e5 * eps() * vsm(f)
    @test err < tol

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2))
    f = unbndfun(op, MStruct(domain = dom, exponents = [2, 2]), singPref)
    I = sum(f)
    @test length(I) == 1 && isequal(s(I), Inf)

    # Blow-up function:
    op = x -> x
    f = unbndfun(op, MStruct(domain = dom, exponents = [1, 1]), singPref)
    I = sum(f)
    @test all(isnan, I)

    ## Functions on [a inf]:

    # Set the domain:
    dom = [1.0, Inf]

    op = x -> exp(-x)
    f = unbndfun(op, MStruct(domain = dom))
    I = s(sum(f))
    IExact = exp(-1)
    err = abs(I - IExact)
    tol = 1e5 * eps() * vsm(f)
    @test err < tol

    op = x -> x * exp(-x)
    f = unbndfun(op, MStruct(domain = dom))
    I = s(sum(f))
    IExact = 2 * exp(-1)
    err = abs(I - IExact)
    tol = 1e7 * eps() * vsm(f)
    @test err < tol

    op = x -> (1 - exp(-x)) / x^2
    f = unbndfun(op, MStruct(domain = dom))
    I = s(sum(f))
    # This exact value is obtained using Matlab's symbolic toolbox:
    IExact = 0.851504493224078
    err = abs(I - IExact)
    tol = 1e4 * eps() * vsm(f)
    @test err < 10 * tol

    op = x -> 1 / x^2
    f = unbndfun(op, MStruct(domain = dom))
    I = s(sum(f))
    IExact = 1
    err = abs(I - IExact)
    tol = 1e5 * eps() * vsm(f)
    @test err < tol

    # Blow-up function:
    op = x -> x * (5 + exp(-x^3))
    f = unbndfun(op, MStruct(domain = dom, exponents = [0, 1]), singPref)
    I = sum(f)
    @test length(I) == 1 && isequal(s(I), Inf)

    ## Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]

    op = x -> exp(x)
    f = unbndfun(op, MStruct(domain = dom))
    I = s(sum(f))
    IExact = exp(-3 * pi)
    err = abs(I - IExact)
    tol = 5e4 * eps() * vsm(f)
    @test err < tol

    op = x -> x * exp(x)
    f = unbndfun(op, MStruct(domain = dom))
    I = s(sum(f))
    IExact = -exp(-3 * pi) * (3 * pi + 1)
    err = abs(I - IExact)
    tol = 1e4 * eps() * vsm(f)
    @test err < 10 * tol

    op = x -> (1 - exp(x)) / x^2
    f = unbndfun(op, MStruct(domain = dom))
    I = s(sum(f))
    # This exact value is obtained using Matlab's symbolic toolbox:
    IExact = 0.106102535711326
    err = abs(I - IExact)
    tol = 1e5 * eps() * vsm(f)
    @test err < tol

    op = x -> 1 / x^2
    f = unbndfun(op, MStruct(domain = dom))
    I = s(sum(f))
    IExact = 1 / (3 * pi)
    err = abs(I - IExact)
    tol = 2e4 * eps() * vsm(f)
    @test err < tol

    op = x -> 1 / x^2
    f = unbndfun(op, MStruct(domain = dom, exponents = [-2, 0]), singPref)
    I = s(sum(f))
    IExact = 1 / (3 * pi)
    err = abs(I - IExact)
    tol = 5e3 * eps() * vsm(f)
    @test err < tol

    op = x -> 0 * x + 2
    f = unbndfun(op, MStruct(domain = dom))
    I = sum(f)
    @test length(I) == 1 && isequal(s(I), Inf)

    # Chebfun-level checks (need the chebfun constructor with exponents and
    # MATLAB's f3(1) = f3(1), i.e. setting a point value / breakpoint):
    @testset "chebfun" begin
        vsc = f -> maximum(ChebfunCore.vscale(f))
        IMathematica = 0.88622692545274
        f1 = chebfun(t -> sqrt(t) / exp(t), [0, Inf], "exps", [0.5, 0])
        @test abs(s(sum(f1)) - IMathematica) < 5e1 * eps() * vsc(f1)
        f2 = chebfun(t -> sqrt(t) / exp(t), [0, 1, Inf], "exps", [0.5, 0, 0, 0])
        @test abs(s(sum(f2)) - IMathematica) < 1e3 * eps() * vsc(f2)
        # MATLAB f3 = f1; f3(1) = f3(1) (introduces a breakpoint at 1):
        f3 = copy(f1)
        f3[1] = f3(1)
        @test abs(s(sum(f3)) - IMathematica) < 1e3 * eps() * vsc(f3)
    end
end

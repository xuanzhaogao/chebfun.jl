# Port of tests/chebfun/test_aaa.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: linspace, warning_off, warning_on

# MATLAB gamma: Inf at the poles (Julia's gamma throws a DomainError there).
_mgamma(x::Real) = (x <= 0 && isinteger(x)) ? Inf : gamma(x)
_mgamma(x::Complex) = gamma(x)

@testset "chebfun/aaa" begin
    tol = 1e4 * eps()

    warning_off("AAA:Froissart")

    Z = linspace(-1, 1, 1000)
    F = exp.(Z)
    r, _, _, _, zj = aaa(F, Z; nargout = 5)
    @test norm(F - r(Z), Inf) < tol
    @test isnan(r(NaN))                       # check that r(NaN) = NaN
    @test !isinf(r(Inf))                      # r(inf) = sum(w.*f)/sum(w)
    m1 = length(zj)
    r, _, _, _, zj = aaa(F, Z, "mmax", m1 - 1; nargout = 5)
    @test length(zj) == m1 - 1
    r, _, _, _, zj = aaa(F, Z, "tol", 1e-3; nargout = 5)
    @test length(zj) < m1

    #
    Z = linspace(-1, 1, 1000)
    Fh = z -> tan(pi * z)
    r, pol, res, zer = aaa(Fh, Z; nargout = 4)
    @test norm(Fh.(Z) - r(Z), Inf) < 10 * tol
    @test minimum(abs.(zer)) < tol
    @test minimum(abs.(pol .- 0.5)) < tol
    @test minimum(abs.(res)) > 1e-13          # Test for spurious poles.

    # Two very short cases.
    Z = [0, 1]
    F = [1, 2]
    r = aaa(F, Z)
    @test norm(F - r(Z), Inf) < tol
    Z = [0, 1, 2]
    F = [1, 0, 0]
    r = aaa(F, Z)
    @test norm(F - r(Z), Inf) < tol

    # Check for exact scale-invariance
    Z = linspace(0.3, 1.5)
    F = exp.(Z) ./ (1 + 1im)
    r1 = aaa(F, Z)
    r2 = aaa(2.0^311 * F, Z)
    r3 = aaa(2.0^-311 * F, Z)
    @test r1(0.2im) == 2.0^-311 * r2(0.2im)
    @test r1(1.4) == 2.0^311 * r3(1.4)

    # Make sure the gamma function gives something reasonable:
    r = aaa(_mgamma)
    @test abs(r(1.5) - gamma(1.5)) < 1e-3

    #
    Z = randn(10000) + 3im * randn(10000)
    fz = z -> log(5 - z) / (1 + z^2)
    r = aaa(fz.(Z), Z)
    @test abs(r(0) - fz(0)) < tol

    # Test behavior for string inputs:
    Z = linspace(-1, 1, 10001)
    r1 = aaa(x -> abs(x), Z)
    r2 = aaa("abs(x)", Z)
    x = -1 + 2 * rand()
    @test r1(x) == r2(x)
    Z = linspace(-0.9, 0.9, 51)
    @test abs(aaa("erf(x)", Z)(0.25) - 0.27632639016823679) < tol
    @test aaa("1", Z)(0.25) == 1
    @test aaa("1")(0.25) == 1
    @test aaa("0")(0.25) == 0

    # Test that constructor does not fail when a data value is infinite:
    Z = linspace(-1, 1)
    r = aaa(_mgamma.(Z), Z)
    @test abs(r(0.63) - gamma(0.63)) < 1e-3

    # Test for NaNs
    X = linspace(0, 20)
    F = sin.(X) ./ X
    r = aaa(F, X)
    @test abs(r(2) - sin(2) / 2) < 1e-3

    # A couple of tests of residues
    X = linspace(-1.337, 2, 537)
    r, pol, res = aaa(exp.(X) ./ X, X; nargout = 3)
    ii = findall(abs.(pol) .< 1e-8)
    @test length(ii) == 1 && abs(res[ii[1]] - 1) < 1e-10
    r, pol, res = aaa((1 + 1im) * _mgamma.(X), X; nargout = 3)
    ii = findall(abs.(pol .- (-1)) .< 1e-8)
    @test length(ii) == 1 && abs(res[ii[1]] + (1 + 1im)) < 1e-10

    # Make sure Lawson matches minimax and degree differs from mmax
    f = x -> exp(x)
    xx = linspace(-1, 1)
    err_minimax = 1.550669058714149e-7
    r = aaa(f, "degree", 3)
    err_aaa = norm(f.(xx) - r(xx), Inf)
    @test err_aaa / err_minimax < 1.1
    r = aaa(f, "mmax", 4)
    err_aaa = norm(f.(xx) - r(xx), Inf)
    @test err_aaa / err_minimax > 1.1

    # Make sure Lawson bails out if unsuccessful because of machine precision
    xx = linspace(-1, 1)
    r = aaa(tanh, xx)
    err1 = norm(tanh.(xx) - r(xx), Inf)
    r = aaa(tanh, xx, "mmax", 40)
    err2 = norm(tanh.(xx) - r(xx), Inf)
    @test abs(err2 / err1 - 1) < 1.01

    # Make sure Lawson bails out if unsuccessful because of symmetry
    Z = exp.(2im * pi * collect(1:500) / 500)
    F = log.(2 .- Z .^ 4)
    n = 15
    r = aaa(F, Z, "mmax", n + 1, "lawson", 0)
    err1 = norm(F - r(Z), Inf)
    r = aaa(F, Z, "mmax", n + 1)
    err2 = norm(F - r(Z), Inf)
    @test abs(err2 / err1 - 1) < 1.01

    # Make sure Lawson bails out if unsuccessful because of troublesome poles
    Za = linspace(-3, -1, 1000)
    Zb = linspace(1, 3, 1000)
    Z = [Za; Zb]
    F = [sign.(Za); sign.(Zb)]
    n = 12
    r = aaa(F, Z, "mmax", n + 1, "lawson", 0)
    err1 = norm(F - r(Z), Inf)
    r = aaa(F, Z, "mmax", n + 1)
    err2 = norm(F - r(Z), Inf)
    @test abs(err2 / err1 - 1) < 1.01

    # Degree option
    Z = linspace(-1, 1, 1000)
    F = exp.(Z)
    r, pol = aaa(F, Z, "degree", 3; nargout = 2)
    r2, pol2 = aaa(F, Z, "mmax", 4; nargout = 2)
    @test length(pol) == 3
    @test length(pol2) == 3

    # Bug reported by Williams Johns in issue 2423
    X = [1, 2, 3]
    F = [1, 0, 0]
    r = aaa(F, X)
    @test norm(F - r(X)) == 0

    X = chebpts(200)
    F = max.(X, 0)
    r = aaa(F, X, "degree", 4, "lawson", 100, "damping", 0.2)
    err = norm(F - r(X), Inf)
    @test abs(err - 0.006) < 0.002
    r = aaa(F, X, "degree", 4, "lawson", 100, "damping", 0.5, "sign", 1)
    err = norm(F - r(X), Inf)
    @test abs(err - 0.006) < 0.002

    X = chebpts(1000, [0, 10])
    F = 1 ./ (1 .+ exp.(5 ./ (X .- 2)))       # Fermi-Dirac
    r = aaa(F, X, "degree", 12, "lawson", 100, "damping", 0.85, "sign", 1)
    err = norm(F - r(X), Inf)
    @test abs(err - 0.000035) < 0.0001

    f = x -> max(x, 0)
    r = aaa(f, "degree", 8, "damping", 0.5, "lawson", 200)
    xx = linspace(-1, 1, 300)
    err = norm(f.(xx) - r(xx), Inf)
    @test abs(err - 0.0006) < 0.001

    Z = linspace(-1, 1, 100)
    F = exp.(Z)
    r = aaa(F, Z, "deriv_deg", 1)
    err = norm(F - r[2](Z), Inf)
    @test abs(err) < 1e-12

    Z = linspace(-1, 1, 100)
    F = sin.(Z)
    r = aaa(F, Z, "deriv_deg", 4)
    @test r isa AbstractVector && length(r) == 5

    Z = linspace(-1, 1, 100)
    F = sin.(Z)
    r = aaa(F, Z, "deriv_deg", 4)
    err = norm(F - r[5](Z), Inf)
    @test abs(err) < 1e-7

    Z = linspace(-1, 1, 100)
    F = Z .^ 3
    r = aaa(F, Z, "deriv_deg", 1)
    err = norm(3 * Z .^ 2 - r[2](Z), Inf)
    @test abs(err) < 1e-12

    Z = linspace(-1, 1, 100)
    F = 1e-100 * exp.(Z)
    r = aaa(F, Z, "deriv_deg", 1)
    err = norm(F - r[2](Z), Inf)
    @test abs(err) < 1e-112

    Z = linspace(-1e100, 1e100, 100)
    F = exp.(1e-100 * Z)
    r = aaa(F, Z, "deriv_deg", 1)
    err = norm(1e-100 * F - r[2](Z), Inf)
    @test abs(err) < 1e-112

    Z = exp.(2im * pi * collect(0:99) / 100)
    F = sqrt.(2 .- Z)
    rr = aaa(F, Z, "degree", 6, "deriv_deg", 1)
    r = rr[1]
    err = abs(norm(F - r(Z), Inf) - 1.19e-11)
    @test abs(err) < 1e-12
    rp = rr[2]
    @test abs(rp(1) + 0.5) < 1e-6

    Z = linspace(-1, 1, 100)
    F = Z + 1 ./ (Z .- 1.5)
    r, pol, res = aaa(F, Z; nargout = 3)      # residual computation check
    _, ii = findmin(abs.(pol .- 1.5))
    err = res[ii] - 1
    @test abs(err) < 1e-8

    Z = 10 .^ linspace(-15, 0, 300)
    F = Z .^ (1 / 2)
    r = aaa(F, Z)                             # this test checks diag scaling is working
    ZZ = 10 .^ linspace(-15, 0, 500)
    err = norm(r(ZZ) - sqrt.(ZZ), Inf)
    @test err < 1e-8

    warning_on("AAA:Froissart")
end

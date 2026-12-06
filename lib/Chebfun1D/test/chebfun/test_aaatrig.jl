# Port of tests/chebfun/test_aaatrig.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: linspace, mmod, warning_off, warning_on

_mgamma_t(x::Real) = (x <= 0 && isinteger(x)) ? Inf : gamma(x)

@testset "chebfun/aaatrig" begin
    tol = 1e4 * eps()

    warning_off("CHEBFUN:aaatrig:Froissart")

    # R2025a uses both support points even when the two data values agree.
    Z = [0.1, 0.9]
    F = [1.0, 1.0]
    r, _, _, _, zj, fj, wj, errvec, wt = aaatrig(F, Z, "even"; nargout = 9)
    @test r(0.25) == 1
    @test zj == Z && fj == F && wj == [1.0, -1.0] / sqrt(2)
    @test errvec == [0.0, 0.0] && isequal(wt, [NaN, NaN])

    # Do tests for both odd and even approximants
    for form in ("odd", "even")
        Z = linspace(0, 2 * pi, 1000)
        F = exp.(cos.(Z))
        r, _, _, _, zj = aaatrig(F, Z, form; nargout = 5)
        @test norm(F - r(Z), Inf) < 2 * tol
        @test isnan(r(NaN))                   # check that r(NaN) = NaN
        # real infinite evaluation should return nan.  Broken in toplevel
        # revaltrig: Julia's cot/csc(Inf) throw a DomainError (MATLAB: NaN).
        @test isnan(r(Inf))
        @test all(.!isinf.(r([1im; -1im] * Inf)))   # imaginary infinite evaluation should return a finite number
        m1 = length(zj)
        r, _, _, _, zj = aaatrig(F, Z, form, "mmax", m1 - 1; nargout = 5)
        @test length(zj) == m1 - 1
        r, _, _, _, zj = aaatrig(F, Z, form, "tol", 1e-3; nargout = 5)
        @test length(zj) < m1

        Z = linspace(0, 2 * pi, 1000)
        Fh = z -> sin(3 * z) * cos(7 * z) / sin(2 * z - 1im)
        r, pol, res, zer = aaatrig(Fh, Z, form, "cleanup", 0; nargout = 4)
        @test norm(Fh.(Z) - r(Z), Inf) < 10 * tol
        @test minimum(abs.(zer .- pi / 2)) < tol
        @test minimum(abs.(real.(pol .- 0.5im .- pi / 2))) < tol

        # Case |Z| = 2: needs special treatment.
        Z = [0, 1]
        F = [1, 2]
        r = aaatrig(F, Z, form)
        @test norm(F - r(Z), Inf) < tol

        # Check for exact scale-invariance
        Z = linspace(0.3, 1.5)
        F = exp.(Z) ./ (1 + 1im)
        r1 = aaatrig(F, Z, form)
        r2 = aaatrig(2.0^311 * F, Z, form)
        r3 = aaatrig(2.0^-311 * F, Z, form)
        @test r1(0.2im) == 2.0^-311 * r2(0.2im)
        @test r1(1.4) == 2.0^311 * r3(1.4)

        Random.seed!(0)
        Z = pi * randn(10000) + 1im * randn(10000)
        fz = z -> log(5 - tan(z / 2)) / (1 + tan(z / 2)^2)
        r = aaatrig(fz.(Z), Z, form)
        @test abs(r(0) - fz(0)) < tol

        # Test behavior for string inputs:
        Z = linspace(-1, 1, 10001)
        r1 = aaatrig(x -> abs(tan(x / 2)), Z, form)
        r2 = aaatrig("abs(tan(x/2))", Z, form)
        x = -1 + 2 * rand()
        @test r1(x) == r2(x)
        Z = linspace(-0.9, 0.9, 51)
        r1 = aaatrig(x -> Chebfun1D.merf(sin(x)), Z, form)
        actual = aaatrig("erf(sin(x))", Z, form)(0.25)
        expected = form == "odd" ? 0.27357276974044514 : 0.27357276974047229
        @test actual == r1(0.25) && abs(actual - expected) < 1e-13
        r, pol, res, zer, zj, fj, wj = aaatrig("1", Z, form; nargout = 7)
        @test r(0.25) == 1 && isempty(pol) && isempty(res) && isempty(zer)
        @test length(zj) == length(fj) == length(wj) == 1
        @test aaatrig("1", form)(0.25) == 1
        @test aaatrig("0", form)(0.25) == 0

        # Test that constructor does not fail when a data value is infinite:
        Z = linspace(-1, 1)
        r = aaatrig(_mgamma_t.(Z), Z, form, "cleanup", 0)
        @test abs(r(0.63) - gamma(0.63)) < 1e-3

        # Test for NaNs
        X = linspace(0, pi)
        F = sin.(X) ./ X
        r = aaatrig(F, X, form)
        @test abs(r(2) - sin(2) / 2) < 1e-3

        # A couple of tests of residues (as in MATLAB, these use the default form)
        X = linspace(-1.337, 2, 537)
        r, pol, res = aaatrig(cot.(X / 2) .* exp.(1im * tan.(X / 2)), X; nargout = 3)
        ii = findall(abs.(mmod.(real.(pol), 2 * pi)) .< 1e-8)
        @test length(ii) == 1 && abs(res[ii[1]] - 2) < 1e-10
        r, pol, res = aaatrig(tan.(X / 2) .* log.(5 .+ sin.(X)), X; nargout = 3)
        ii = findall(abs.(pol .- pi) .< 1e-8)
        @test length(ii) == 1 && abs(res[ii[1]] + 2 * log(5)) < 1e-8

        # Make sure Lawson bails out if unsuccessful because of machine precision
        xx = linspace(-1, 1)
        r = aaatrig(tanh, xx, form)
        err1 = norm(tanh.(xx) - r(xx), Inf)
        r = aaatrig(tanh, xx, form, "mmax", 40)
        err2 = norm(tanh.(xx) - r(xx), Inf)
        @test abs(err2 / err1 - 1) < 1.01

        # Make sure Lawson bails out if unsuccessful because of symmetry
        Z = exp.(2im * pi * collect(1:500) / 500)
        F = log.(2 .- sin.(Z) .^ 4)
        n = 15
        r = aaatrig(F, Z, form, "mmax", n + 1, "lawson", 0)
        err1 = norm(F - r(Z), Inf)
        r = aaatrig(F, Z, form, "mmax", n + 1)
        err2 = norm(F - r(Z), Inf)
        @test abs(err2 / err1 - 1) < 1.01

        # Make sure Lawson bails out if unsuccessful because of troublesome poles
        Za = chebpts(1000, [-3, -1])
        Zb = chebpts(1000, [1, 3])
        Z = [Za; Zb]
        F = [sign.(Za); sign.(Zb)]
        n = 12
        r = aaatrig(F, Z, form, "mmax", n + 1, "lawson", 0)
        err1 = norm(F - r(Z), Inf)
        r = aaatrig(F, Z, form, "mmax", n + 1)
        err2 = norm(F - r(Z), Inf)
        @test abs(err2 / err1 - 1) < 1.01

        # Degree option
        Z = linspace(-1, 1, 1000)
        F = exp.(Z)
        r, pol = aaatrig(F, Z, form, "degree", 3; nargout = 2)
        r2, pol2 = aaatrig(F, Z, form, "mmax", 4; nargout = 2)
        @test length(pol) <= 4
        @test length(pol2) <= 4
        @test norm(r(Z) - r2(Z)) < 1e-10
    end

    warning_on("CHEBFUN:aaatrig:Froissart")
end

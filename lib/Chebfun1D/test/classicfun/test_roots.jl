# Port of tests/classicfun/test_roots.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, SpecialFunctions
using ChebfunCore: MStruct, feval, roots, mpower
using Base: get
using Chebfun1D: unbndfun

@testset "classicfun/roots" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    singPref = copy(pref)
    singPref.blowup = true

    # Set a domain for BNDFUN.
    data = MStruct(domain = [-2.0, 7.0])

    # Test roots of a bessel BNDFUN:
    mp = x -> (x + 2) * 100 / 9
    f = bndfun(x -> besselj(0, mp(x)), data, pref)
    r = mp.(roots(f))
    exact = [2.40482555769577276862163; 5.52007811028631064959660
             8.65372791291101221695437; 11.7915344390142816137431
             14.9309177084877859477626; 18.0710639679109225431479
             21.2116366298792589590784; 24.3524715307493027370579
             27.4934791320402547958773; 30.6346064684319751175496
             33.7758202135735686842385; 36.9170983536640439797695
             40.0584257646282392947993; 43.1997917131767303575241
             46.3411883716618140186858; 49.4826098973978171736028
             52.6240518411149960292513; 55.7655107550199793116835
             58.9069839260809421328344; 62.0484691902271698828525
             65.1899648002068604406360; 68.3314693298567982709923
             71.4729816035937328250631; 74.6145006437018378838205
             77.7560256303880550377394; 80.8975558711376278637723
             84.0390907769381901578795; 87.1806298436411536512617
             90.3221726372104800557177; 93.4637187819447741711905
             96.6052679509962687781216; 99.7468198586805964702799]
    @test length(r) == length(exact) && norm(vec(r) - exact, Inf) < 10 * length(f) * eps()

    # Test roots of an oscillatory BNDFUN:
    k = 100
    f = bndfun(x -> sin(pi * k * x), data, pref)
    r = roots(f)
    rex = collect(-2k:7k) ./ k
    @test length(r) == length(rex) && norm(vec(r) - rex, Inf) < 10 * eps() * vsm(f)

    # Test a perturbed polynomial BNDFUN:
    f = bndfun(x -> (x - 0.1) * (x + 0.9) * x * (x - 0.9) + 1e-14 * x^5, data, pref)
    r = roots(f)
    @test length(r) == 4 && norm(feval(f, r), Inf) < 100 * eps() * vsm(f)

    # Test a some simple polynomials BNDFUN:
    f = bndfun(x -> x, data, pref)
    r = roots(f)
    tol = eps() * vsm(f)
    @test length(r) == 1 && all(abs.(r) .< tol)

    f = bndfun([20.25; 0; 20.25])
    r = roots(f)
    err = norm(r, Inf)
    tol = eps() * vsm(f)
    @test length(r) == 2 && (err < tol)

    # Test some complex roots of BNDFUN:
    f = bndfun(x -> 1 + x^2, data, pref)
    r = roots(f, "complex", 1)
    @test length(r) == 2 && norm(vec(r) - [1im; -1im], Inf) < eps() * vsm(f)

    f = bndfun(x -> (1 + 25 * x^2) * exp(x), MStruct(domain = [-1.0, 1.0]), pref)
    r = roots(f, "complex", 1, "prune", 1)
    @test length(r) == 2 && norm(vec(r) - [1im; -1im] / 5, Inf) < 10 * eps() * vsm(f)

    f = bndfun(x -> sin(10 * pi * x), data, pref)
    r1 = roots(f, "complex", 1, "recurse", 0)
    r2 = roots(f, "complex", 1)
    @test length(r2) >= length(r1)

    # Test an array-valued BNDFUN:
    f = bndfun(x -> [sin(pi * x), cos(pi * x), x^2 + 1], data, pref)
    r = roots(f)
    r2 = [collect(-2.0:7.0); collect(-1.5:6.5); fill(NaN, 11)]
    @test length(r) == length(r2) && all((vec(r) - r2 .< 1e1 * vsm(f) * eps()) .| isnan.(r2))

    # Test on singular BNDFUN.
    pow = -0.5
    op = x -> mpower(x - data.domain[1], pow) * cos(x)
    singData = copy(data)
    singData.exponents = [pow, 0]
    f = bndfun(op, singData, singPref)
    r = roots(f)
    r_exact = [-1 / 2; 1 / 2; 3 / 2] * pi
    err = vec(r) - r_exact
    @test norm(err, Inf) < 1e2 * vsm(f) * eps()

    ## Tests for UNBNDFUN:

    # Functions on [-inf inf]:

    # Set the domain:
    data.domain = [-Inf, Inf]

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2)) - 2
    singData = copy(data)
    singData.exponents = [2, 2]
    f = unbndfun(op, singData, singPref)
    r = roots(f)
    rExact = [-1.4962104914103104707; 1.4962104914103104707]
    err = vec(r) - rExact
    @test norm(err, Inf) < 1e2 * eps() * vsm(f)
end

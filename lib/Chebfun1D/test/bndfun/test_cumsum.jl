# Port of tests/bndfun/test_cumsum.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, mnorm, mpower
using Base: get

@testset "bndfun/cumsum" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    # Set a domain
    dom = [-2.0, 7.0]
    a = dom[1]

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    # Spot-check antiderivatives for a couple of functions. We also check
    # that feval(cumsum(f), a) == 0 each time.

    f = bndfun(x -> exp(x / 10) - 1, MStruct(domain = dom), pref)
    F = cumsum(f)
    F_ex = x -> 10 * exp(x / 10) - x
    err = feval(F, x) - F_ex.(x)
    @test (norm(diff(err), Inf) < 100 * vsm(f) * eps()) &&
          (abs(feval(F, a)) <= vsm(f) * eps())

    f = bndfun(x -> 1 / (1 + x^2), MStruct(domain = dom), pref)
    F = cumsum(f)
    F_ex = x -> atan(x)
    err = feval(F, x) - F_ex.(x)
    @test (norm(diff(err), Inf) < 1e3 * vsm(f) * eps()) &&
          (abs(feval(F, a)) <= 1e1 * vsm(f) * eps())

    f = bndfun(x -> cos(1e4 * x), MStruct(domain = dom), pref)
    F = cumsum(f)
    F_ex = x -> sin(1e4 * x) / 1e4
    err = feval(F, x) - F_ex.(x)
    @test (norm(diff(err), Inf) < 1e3 * vsm(f) * eps()) &&
          (abs(feval(F, a)) <= 1e1 * vsm(f) * eps())

    z = exp(2 * pi * im / 6)
    f = bndfun(t -> sinh(t * z), MStruct(domain = dom), pref)
    F = cumsum(f)
    F_ex = t -> cosh(t * z) / z
    err = feval(F, x) - F_ex.(x)
    @test (norm(diff(err), Inf) < 100 * vsm(f) * eps()) &&
          (abs(feval(F, a)) <= vsm(f) * eps())

    # Check that applying cumsum() and direct construction of the
    # antiderivative give the same results (up to a constant).

    f = bndfun(x -> sin(4 * x)^2, MStruct(domain = dom), pref)
    F = bndfun(x -> 0.5 * x - 0.0625 * sin(8 * x), MStruct(domain = dom), pref)
    G = cumsum(f)
    err = feval(G - F, x)
    @test (norm(diff(err), Inf) < 1e2 * vsm(f) * eps()) &&
          (abs(feval(G, a)) < 1e2 * vsm(f) * eps())

    # Check that diff(cumsum(f)) == f and that cumsum(diff(f)) == f up to a
    # constant.

    f = bndfun(x -> x * (x - 1) * sin(x), MStruct(domain = dom), pref)
    g = diff(cumsum(f))
    tol_f = 10 * vsm(f) * eps()
    tol_g = 10 * vsm(g) * eps()

    err = feval(f, x) - feval(g, x)
    @test norm(diff(err), Inf) < 1e2 * max(tol_f, tol_g)
    h = cumsum(diff(f))
    err = feval(f, x) - feval(h, x)
    @test norm(diff(err), Inf) < 10 * max(tol_f, tol_g) &&
          (abs(feval(h, a)) < 10 * max(tol_f, tol_g))

    # Check operation for array-valued bndfun objects.

    f = bndfun(x -> [sin(x), x^2, exp(im * x)], MStruct(domain = dom), pref)
    F_exact = bndfun(x -> [-cos(x), x^3 / 3, exp(im * x) / im], MStruct(domain = dom), pref)
    F = cumsum(f)
    err = feval(F, x) - feval(F_exact, x)
    @test (mnorm(diff(err; dims = 1), Inf) < 10 * vsm(f) * eps()) &&
          all(abs.(feval(F, a)) .< vsm(f) * eps())

    # Test on singular function:
    pref.blowup = true

    # Singularity at one endpoint:
    dom = [-2.0, 7.0]
    pow = -0.64
    op = x -> mpower(x - dom[1], pow)
    data = MStruct()
    data.domain = dom
    data.exponents = [pow, 0]
    f = bndfun(op, data, pref)
    g = cumsum(f)
    vals_g = feval(g, x)
    g_exact = x -> mpower(x - a, pow + 1) / (pow + 1)
    vals_exact = g_exact.(x)
    err = vals_g - vals_exact
    @test norm(err, Inf) < 1e2 * eps() * norm(vals_exact, Inf)

    # TODO: Singularities at both endpoints. (Note, NH has an idea for an
    # improved algorithm for this case. Will add a test once that is
    # implemented.)
end

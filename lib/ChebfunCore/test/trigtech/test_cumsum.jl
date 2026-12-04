# Port of tests/trigtech/test_cumsum.m
using ChebfunCore, Test, LinearAlgebra, Random, Statistics
using ChebfunCore: make, techPref, vscale, mmax

@testset "trigtech/cumsum" begin
    pref = techPref(TrigTech)
    errid = f -> try
        f(); ""
    catch e
        e isa ChebfunError ? e.identifier : sprint(showerror, e)
    end

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Spot-check antiderivatives for a couple of functions.  We verify that the
    # trigtech antiderivatives match the true ones up to a constant by checking
    # that the standard deviation of the difference between the two on a large
    # random grid is small. We also check that feval(cumsum(f), -1) == 0 each
    # time.  (cumsum only works for functions with zero mean.)
    let k = 2, a = 0
        f = make(TrigTech, x -> sin(k * pi * (x - a)) * cos((k + 1) * pi * (x - a)), nothing, pref)
        F = cumsum(f)
        F_ex = x -> ((2k + 1) * cos(pi * (x - a)) - cos((2k + 1) * pi * (x - a))) / (2 * (pi + 2k * pi))
        err = feval(F, x) - F_ex.(x)
        tol = 10 * vscale(F)[1] * eps()
        @test (std(err) < tol) && (abs(feval(F, -1)) < tol)
    end

    let k = 200, a = 0.17
        f = make(TrigTech, x -> sin(k * pi * (x - a)) * cos((k + 1) * pi * (x - a)), nothing, pref)
        F = cumsum(f)
        F_ex = x -> ((2k + 1) * cos(pi * (x - a)) - cos((2k + 1) * pi * (x - a))) / (2 * (pi + 2k * pi))
        err = feval(F, x) - F_ex.(x)
        tol = 100 * vscale(F)[1] * eps()
        @test (std(err) < tol) && (abs(feval(F, -1)) < tol)
    end

    let k1 = 5, a1 = -0.33, k2 = 40, a2 = 0.17
        f = make(TrigTech, x -> sin(k1 * pi * (x - a1)) * cos((k1 + 1) * pi * (x - a1)) +
                                im * sin(k2 * pi * (x - a2)) * cos((k2 + 1) * pi * (x - a2)), nothing, pref)
        F = cumsum(f)
        F_ex = x -> ((2k1 + 1) * cos(pi * (x - a1)) - cos((2k1 + 1) * pi * (x - a1))) / (2 * (pi + 2k1 * pi)) +
                    im * ((2k2 + 1) * cos(pi * (x - a2)) - cos((2k2 + 1) * pi * (x - a2))) / (2 * (pi + 2k2 * pi))
        err = feval(F, x) - F_ex.(x)
        tol = 100 * vscale(F)[1] * eps()
        @test (std(err) < tol) && (abs(feval(F, -1)) < tol)
    end

    # Check that diff(cumsum(f)) == f and that cumsum(diff(f)) == f up to a
    # constant.
    f = make(TrigTech, x -> sin(4 * pi * cos(pi * x)), nothing, pref)
    g = diff(cumsum(f))
    err = feval(f, x) - feval(g, x)
    tol = 10 * vscale(g)[1] * eps()
    @test norm(err, Inf) < 100 * tol
    h = cumsum(diff(f))
    err = feval(f, x) - feval(h, x)
    tol = 10 * vscale(h)[1] * eps()
    @test (std(err) < tol) && (abs(feval(h, -1)) < tol)

    # Check operation for array-valued trigtech objects.
    f = make(TrigTech, x -> [sin(4 * pi * cos(2 * pi * x)), sin(3 * pi * x)], nothing, pref)
    g = diff(cumsum(f))
    err = feval(f, x) - feval(g, x)
    tol = 10 .* vscale(g) .* eps()
    @test all(mmax(abs.(err)) .< 100 .* tol)
    h = cumsum(diff(f))
    err = feval(f, x) - feval(h, x)
    tol = 10 .* vscale(h) .* eps()
    @test all(std(err; dims = 1) .< tol) && all(abs.(feval(h, -1)) .< tol)

    # Check that an error is thrown when the mean of the trigtech is not zero.
    f = make(TrigTech, x -> exp(cos(pi * x)), nothing, pref)
    @test errid(() -> cumsum(f)) == "CHEBFUN:TRIGTECH:cumsum:meanNotZero"

    # Check that an error is thrown when the mean just one of the means of
    # an array-valued trigtech is not zero.
    f = make(TrigTech, x -> [sin(4 * pi * cos(pi * x)), exp(cos(pi * x))], nothing, pref)
    @test errid(() -> cumsum(f)) == "CHEBFUN:TRIGTECH:cumsum:meanNotZero"
end

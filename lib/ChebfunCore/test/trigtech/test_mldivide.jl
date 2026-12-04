# Port of tests/trigtech/test_mldivide.m
using ChebfunCore, Test
using ChebfunCore: make, techPref, vscale

@testset "trigtech/mldivide" begin
    pref = techPref(TrigTech)
    errid = f -> try
        f(); ""
    catch e
        e isa ChebfunError ? e.identifier : sprint(showerror, e)
    end

    # Basic correctness checks.

    # We get a known exact solution in this case.
    f = make(TrigTech, x -> cos(sin(pi * x)), nothing, pref)
    x = f \ f
    err = f - x * f
    @test abs(x[1] - 1) < 10 * vscale(f)[1] * eps()
    @test maximum(abs.(vec(err.coeffs))) < 10 * vscale(f)[1] * eps()

    # Same here.
    f = make(TrigTech, x -> [sin(pi * x), cos(pi * x)], nothing, pref)
    g = make(TrigTech, x -> sin(pi * x + pi / 4), nothing, pref)
    tol_f = 10 * maximum(vscale(f) .* eps())
    tol_g = 10 * maximum(vscale(f) .* eps())
    x = f \ g
    err = g - f * x
    @test maximum(abs.(x - [1 / sqrt(2); 1 / sqrt(2)])) < max(tol_f, tol_g)
    @test maximum(abs.(vec(err.values))) < max(tol_f, tol_g)

    # A known least-squares solution.
    f = make(TrigTech, x -> [1.0, cos(pi * x), sin(pi * x)], nothing, pref)
    g = make(TrigTech, x -> cos(pi * x), nothing, pref)
    tol_f = 10 * maximum(vscale(f) .* eps())
    tol_g = 10 * maximum(vscale(f) .* eps())
    x = f \ g
    @test maximum(abs.(x - [0; 1; 0])) < max(tol_f, tol_g)

    # Check error conditions.

    # MLDIVIDE doesn't work between a TRIGTECH and a non-TRIGTECH.
    f = make(TrigTech, x -> [sin(pi * x), cos(pi * x), exp(im * pi * x)], nothing, pref)
    @test errid(() -> f \ 2) == "CHEBFUN:TRIGTECH:mldivide:trigtechMldivideUnknown"
end

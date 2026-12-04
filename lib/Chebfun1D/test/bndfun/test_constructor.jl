# Port of tests/bndfun/test_constructor.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, mpower
using Base: get

@testset "bndfun/constructor" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    # Set the domain
    dom = [-2.0, 7.0]

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    # Test on a scalar-valued function for interpolation:
    f = x -> sin(x) / x
    g = bndfun(f, MStruct(domain = dom), pref)
    @test abs(1 - feval(g, 0.0)) < 10 * vsm(g) * eps()

    # Test on an array-valued function for interpolation:
    f = x -> [sin(x) / x, sin(x - 3) / (x - 3)]
    g = bndfun(f, MStruct(domain = dom), pref)
    gv = [feval(g, 0.0) feval(g, 3.0)]
    @test norm(ones(1, 2) - [gv[1] gv[4]], Inf) < 10 * vsm(g) * eps()

    # Some other tests:

    # This should fail with an error:
    msg = try
        f = x -> x + NaN
        bndfun(f, MStruct(domain = dom), pref)
        ""
    catch ME
        ME isa ChebfunError ? ME.message : sprint(showerror, ME)
    end
    @test msg == "Too many NaNs/Infs to handle."

    # As should this:
    msg = try
        f = x -> x + Inf
        bndfun(f, MStruct(domain = dom), pref)
        ""
    catch ME
        ME isa ChebfunError ? ME.message : sprint(showerror, ME)
    end
    @test msg == "Too many NaNs/Infs to handle."

    # Test that the extrapolation option avoids endpoint evaluations.
    pref.techPrefs.extrapolate = true
    F = function (x)
        if abs(x) == 1
            error("Extrapolate should prevent endpoint evaluation.")
        end
        return sin(x)
    end
    ok = try
        bndfun(x -> [F(x), F(x)], MStruct(domain = dom), pref)
        true
    catch ME
        false
    end
    @test ok

    # Test on singular function:
    powl = -0.5
    powr = -1.6
    op = x -> mpower(x - dom[1], powl) * mpower(x - dom[2], powr) * sin(x)
    pref.blowup = true
    data = MStruct()
    data.domain = dom
    data.exponents = [powl, powr]
    f = bndfun(op, data, pref)
    vals_f = feval(f, x)
    vals_exact = op.(x)
    err = vals_f - vals_exact
    @test norm(err, Inf) < 1e3 * eps() * norm(vals_exact, Inf)
end

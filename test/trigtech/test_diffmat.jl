# Port of tests/trigtech/test_diffmat.m
#
# The MATLAB test uses the differentiation matrices of the trigcolloc class
# (`trigcolloc.diffmat(n, p)`, ported in the chebop component as
# `diffmat(TrigColloc, n, p)`) and the top-level `trigpts(n)`.  Until
# TrigColloc exists the checks are marked broken.
using Chebfun, Test, LinearAlgebra
using Chebfun: make, techPref, vscale, diffmat

@testset "trigtech/diffmat" begin
    pref = techPref(TrigTech)
    if !isdefined(Chebfun, :TrigColloc)
        @test_broken isdefined(Chebfun, :TrigColloc)
    else
        valsDisc = getfield(Chebfun, :TrigColloc)
        D_(n, p) = Chebfun.trigcolloc_diffmat(n, p)   # MATLAB trigcolloc.diffmat(n, p)

        # 1st-order derivative:
        # Force n to be odd:
        op = x -> exp(cos(pi * x))
        f = make(TrigTech, op, nothing, pref)
        n = length(f)
        if rem(n, 2) == 0
            n = n + 1
            x = trigpts(n)
            v = op.(x)
        else
            x = trigpts(n)
            v = vec(get(f, :values))
        end
        D = D_(n, 1)
        df = D * v
        df_exact = x -> -pi * sin(pi * x) * exp(cos(pi * x))
        err = df_exact.(x) - df
        @test norm(err, Inf) < 1e3 * vscale(f)[1] * eps()

        a = 10; b = 20
        f = make(TrigTech, x -> cos(a * pi * sin(b * pi * x)), nothing, pref)
        n = length(f)
        if rem(n, 2) == 0
            n = n + 1
            x = trigpts(n)
            v = op.(x)
        else
            x = trigpts(n)
            v = vec(get(f, :values))
        end
        D = D_(n, 1)
        df = D * v
        df_exact = x -> -pi^2 * a * b * cos(b * pi * x) * sin(a * pi * sin(b * pi * x))
        err = df_exact.(x) - df
        @test norm(err, Inf) < 1e7 * vscale(f)[1] * eps()

        # Force n to be even:
        op = x -> exp(-50 * x^2)
        f = make(TrigTech, op, nothing, pref)
        n = length(f)
        if rem(n, 2) == 1
            n = n + 1
            x = trigpts(n)
            v = op.(x)
        else
            x = trigpts(n)
            v = vec(get(f, :values))
        end
        D = D_(n, 1)
        df = D * v
        df_exact = x -> -100 * x * exp(-50 * x^2)
        err = df_exact.(x) - df
        @test norm(err, Inf) < 1e3 * vscale(f)[1] * eps()

        a1 = 4; b1 = 3; a2 = 6; b2 = 4
        op = x -> cos(a1 * pi * sin(b1 * pi * x)) + im * cos(a2 * pi * sin(b2 * pi * x))
        f = make(TrigTech, op, nothing, pref)
        n = length(f)
        if rem(n, 2) == 1
            n = n + 1
            x = trigpts(n)
            v = op.(x)
        else
            x = trigpts(n)
            v = vec(get(f, :values))
        end
        D = D_(n, 1)
        df = D * v
        df_exact = x -> -pi^2 * a1 * b1 * cos(b1 * pi * x) * sin(a1 * pi * sin(b1 * pi * x)) -
                        im * pi^2 * a2 * b2 * cos(b2 * pi * x) * sin(a2 * pi * sin(b2 * pi * x))
        err = df_exact.(x) - df
        @test norm(err, Inf) < 1e5 * vscale(f)[1] * eps()

        # 2nd-order derivative (odd n & even n):
        op = x -> exp(cos(4 * pi * x)) - 1
        f = make(TrigTech, op, nothing, pref)
        n = length(f)
        x = trigpts(n)
        v = vec(get(f, :values))
        D2 = D_(n, 2)
        df2 = D2 * v
        df2_exact = x -> -16 * pi^2 * exp(cos(4 * pi * x)) * (cos(4 * pi * x) + cos(4 * pi * x)^2 - 1)
        err = df2_exact.(x) - df2
        @test norm(err, Inf) < 5e5 * vscale(f)[1] * eps()

        n = n + 1
        x = trigpts(n)
        v = op.(x)
        D2 = D_(n, 2)
        df2 = D2 * v
        err = df2_exact.(x) - df2
        @test norm(err, Inf) < 5e5 * vscale(f)[1] * eps()

        # Check higher-order derivatives:
        # Odd p:
        op = x -> sin(pi * x)
        f = make(TrigTech, op, nothing, pref)
        n = length(f)
        x = trigpts(n)
        v = vec(get(f, :values))
        D5 = D_(n, 5)
        df5 = D5 * v
        df5_exact = x -> pi^5 * cos(pi * x)
        err = df5_exact.(x) - df5
        @test norm(err, Inf) < 1e3 * vscale(f)[1] * eps()

        n = n + 1
        x = trigpts(n)
        v = op.(x)
        D5 = D_(n, 5)
        df5 = D5 * v
        err = df5_exact.(x) - df5
        @test norm(err, Inf) < 1e3 * vscale(f)[1] * eps()

        # Even p:
        op = x -> sin(pi * x)
        f = make(TrigTech, op, nothing, pref)
        n = length(f)
        x = trigpts(n)
        v = vec(get(f, :values))
        D6 = D_(n, 6)
        df6 = D6 * v
        df6_exact = x -> -pi^6 * sin(pi * x)
        err = df6_exact.(x) - df6
        @test norm(err, Inf) < 1e4 * vscale(f)[1] * eps()

        n = n + 1
        x = trigpts(n)
        v = op.(x)
        D6 = D_(n, 6)
        df6 = D6 * v
        err = df6_exact.(x) - df6
        @test norm(err, Inf) < 1e5 * vscale(f)[1] * eps()
    end
end

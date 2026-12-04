# Port of tests/chebfun/test_erfX.m
# (The MATLAB file defines its own local `normest(f, dom)`: the inf-norm of f
# at random points.  It is `normest_rand` here.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: mnorm

@testset "chebfun/erfX" begin
    pref = chebfunpref()

    function normest_rand(f, dom = nothing)
        Random.seed!(6178)
        local xs
        if dom === nothing
            xs = 2 .* rand(100) .- 1
        else
            xs = sum(dom) .* rand(10) .- dom[1]
        end
        return mnorm(feval(f, xs), Inf)
    end

    F = (erf, erfinv, erfc, erfcx, x -> erfcinv(x + 1))

    for k in eachindex(F)
        f = chebfun(sin, pref)
        g = F[k](f)
        h = chebfun(x -> F[k](sin(x)), pref)
        @test normest_rand(g - h) < 10 * eps()                  # pass(k, 1)

        f = chebfun(x -> [sin(x), exp(x - 1.1), x / 2], pref)
        g = F[k](f)
        h = chebfun(x -> [F[k](sin(x)), F[k](exp(x - 1.1)), F[k](x / 2)], pref)
        @test normest_rand(g - h) < 10 * eps() * vscale(h)      # pass(k, 2)
    end
end

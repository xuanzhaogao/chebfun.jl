# Port of tests/chebfun/test_end.m
#
# MATLAB f(end), f(end, 2), f(0, end), f(:, end) -> f[end], f[end, 2],
# f[0, end], f[:, end]  (getindex mirrors MATLAB's '()' indexing).
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random

@testset "chebfun/end" begin
    pref = chebfunpref()

    function normest(f, dom = nothing)
        local x
        # Generate a few random points to use as test values.
        seedRNG(6178)
        if dom === nothing
            x = 2 .* rand(100) .- 1
        else
            x = sum(dom) .* rand(10) .- dom[1]
        end
        return norm(vec(feval(f, x)), Inf)
    end

    #% test end in infinite dimension:
    # Scalar:
    f = chebfun(x -> sin(pi * x))
    out = f[end]
    @test out isa Number && abs(out) < eps()

    # Array:
    f = chebfun(x -> [sin(pi * x), cos(pi * x), x])
    out = f[end]
    @test out isa AbstractArray{<:Number} && size(out) == (1, 3) &&
          norm(vec(out) - [0, -1, 1], Inf) < eps()
    out = f[end, 2]
    @test out isa Number && abs(out + 1) < eps()

    # transpose
    g = transpose(f)
    out = g[end]
    @test out isa AbstractArray{<:Number} && size(out) == (3,) &&
          norm(out - [0, -1, 1], Inf) < eps()

    #% test end in scalar dimension:
    f = chebfun(x -> [sin(pi * x), cos(pi * x), x])
    out = f[0, end]
    @test out isa Number && abs(out) < eps()
    g = transpose(f)
    out = f[0, end]
    @test out isa Number && abs(out) < eps()

    #% test use of ':'
    f = chebfun(x -> [sin(pi * x), cos(pi * x), x])
    out = f[end, :]
    @test out isa AbstractArray{<:Number} && size(out) == (1, 3) &&
          norm(vec(out) - [0, -1, 1], Inf) < eps()
    out = f[:, end]
    x = chebfun(x -> x)
    @testset "minus" begin   # (minus is ported by the arith group)
        err = normest(out - x)
        @test err < eps()
    end

    # Transpose:
    g = transpose(f)
    out = g[end, :]
    @testset "minus transposed" begin
        err = normest(out - transpose(x))
        @test err < eps()
    end
    out = g[:, end]
    @test out isa AbstractArray{<:Number} && size(out) == (3,) &&
          norm(out - [0, -1, 1], Inf) < eps()

    #% Test on singular function:

    # Set a domain:
    dom = [-2, 7]
    pow = -0.5
    # (complex for x < 7, as in MATLAB: use mpower)
    opm = x -> ChebfunCore.mpower(x - dom[2], pow) * sin(100 * x)
    f = chebfun(opm, dom, "exps", [0, pow], "splitting", "on")
    out = f[end]
    @test out isa Number

    #% Test for function defined on unbounded domain:

    # Set a domain:
    dom = [0, Inf]
    # (MATLAB's sin(Inf) is NaN; Julia's throws a DomainError.)
    msin(x) = isinf(x) ? NaN : sin(x)
    op = x -> 0.75 + msin(10 * x) / exp(x)
    f = chebfun(op, dom, "splitting", "on")
    out = f[end]
    @test out isa Number && abs(out - 0.75) < 1e2 * eps()
end

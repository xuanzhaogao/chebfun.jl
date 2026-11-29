# Port of tests/chebfun/test_cf.m
# (Based on the Chebfun v4 test written by LNT & Joris Van Deun, Dec. 4, 2009.)
using Chebfun, Test, LinearAlgebra
using Chebfun: linspace

function _hasm_cf(f, types...)
    f isa Symbol && (isdefined(Chebfun, f) || return false; f = getfield(Chebfun, f))
    hasmethod(f, Tuple{types...}) || return false
    return occursin("ChebFun", string(which(f, Tuple{types...}).sig))
end

@testset "chebfun/cf" begin
    # needs calculus: chebcoeffs, norm; struct: issing, cheb2quasi; core:
    # newDomain, defineInterval; arith: abs, rdivide.
    HAS_POLY = _hasm_cf(:chebcoeffs, ChebFun, Int) && _hasm_cf(:issing, ChebFun)
    HAS_RAT = HAS_POLY && _hasm_cf(:newDomain, ChebFun, Vector{Float64}) &&
              _hasm_cf(:defineInterval, ChebFun, Vector{Float64}, ChebFun)
    HAS_ARITH = _hasm_cf(abs, ChebFun) && _hasm_cf(:rdivide, ChebFun, ChebFun) &&
                _hasm_cf(LinearAlgebra.norm, ChebFun, Float64)
    HAS_QUASI = _hasm_cf(:cheb2quasi, ChebFun)
    pref = chebfunpref()

    if HAS_POLY
        f = chebfun(exp, pref)
        p, q, r, lam = cf(f, 2; nargout = 4)
        @test abs(lam - 0.045017) < 1e-4

        f = chebfun(x -> exp(-1 + x / 2), [0, 4], pref)
        p, q, r, lam = cf(f, 2; nargout = 4)
        @test abs(lam - 0.045017) < 1e-4
    else
        @test_broken false   # needs calculus: chebcoeffs(::ChebFun, n); struct: issing
    end

    x = chebfun(x -> x, [-1, 1], pref)

    if HAS_RAT
        f = cos(x)
        p, q = cf(f, 1, 1; nargout = 2)
        @test abs(p(0.3) - 0.77015046914) < 1e-4
    else
        @test_broken false   # needs core: newDomain, defineInterval
    end

    if HAS_RAT && HAS_ARITH
        f = abs(x)
        p, q = cf(f, 4, 4, 100; nargout = 2)
        @test norm(f - p ./ q) < 0.05
    else
        @test_broken false   # needs arith: abs, rdivide; calculus: norm
    end

    if HAS_RAT
        f = exp(exp(x))
        p, q, r = cf(f, 0, 10; nargout = 3)
        xx = linspace(-1, 1, 17)
        @test norm(f(xx) - r(xx)) < 1e-4

        # Test an example that is not based on the domain [-1, 1].
        f = chebfun(exp, [2, 6], pref)
        p, q, r = cf(f, 5, 5; nargout = 3)
        xx = linspace(2, 6, 100)
        @test norm(feval(f, xx) - r(xx), Inf) < 1e-6
    else
        @test_broken false   # needs core: newDomain, defineInterval
    end

    # Test CF with quasimatrix and array-valued input to ensure the output is of
    # the correct form.
    if HAS_RAT && HAS_QUASI
        f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, 1], pref)
        p, q, r, s = cf(f, 2, 2; nargout = 4)
        @test (length(p.columns) == 3) && (length(q.columns) == 3) && (length(r) == 3) && (length(s) == 3)

        f = transpose(cheb2quasi(f))
        p, q, r, s = cf(f, 2, 2; nargout = 4)
        @test (length(p.columns) == 3) && (length(q.columns) == 3) && (length(r) == 3) &&
              (length(s) == 3) && p.columns[1].isTransposed && q.columns[1].isTransposed &&
              (r isa AbstractVector) && (s isa AbstractVector)
    else
        @test_broken false   # needs struct: cheb2quasi, numel/transpose of quasimatrices
    end
end

# Port of tests/chebfun/test_range.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random

function t_range_r_exact(x)
    y = zeros(size(x))
    ind1 = x .<= 1
    y[ind1] = x[ind1] - x[ind1] .^ 2
    ind2 = x .> 1
    y[ind2] = x[ind2] .^ 2 - x[ind2]
    return y
end

@testset "chebfun/range" begin
    pref = chebfunpref()
    seedRNG(6178)
    x = 2 .* rand(100) .- 1

    # Empty input.
    @test isempty(range(chebfun()))

    # Scalar row and column input.
    f = chebfun(x -> x, [-1, 0, 1])
    @test begin
        err = abs(range(f) - 2)
        tol = 10 * vscale(f) * eps()
        err < tol
    end
    @test begin
        ft = transpose(f)
        err = abs(range(ft) - 2)
        tol = 10 * vscale(ft) * eps()
        err < tol
    end

    # Array-valued column and column quasimatrix inputs.
    fa = chebfun(x -> [x, x^2], [0, 1, 2])
    @test begin
        err = norm(range(fa) - [2 4], Inf)
        tol = 10 * vscale(fa) * eps()
        err < tol
    end
    @test begin
        fq = cheb2quasi(fa)
        err = norm(range(fq) - [2 4], Inf)
        tol = 10 * vscale(fq) * eps()
        err < tol
    end
    @test begin
        ra = range(fa, 2)
        err = norm(feval(ra, x) - t_range_r_exact(x), Inf)
        tol = 10 * vscale(ra) * eps()
        err < tol
    end
    @test begin
        fq = cheb2quasi(fa)
        rq = range(fq, 2)
        err = norm(feval(rq, x) - t_range_r_exact(x), Inf)
        tol = 10 * vscale(rq) * eps()
        err < tol
    end

    # Array-valued row and row quasimatrix inputs.
    @test begin
        fat = transpose(fa)
        err = norm(range(fat, 2) - [2, 4], Inf)
        tol = 10 * vscale(fa) * eps()
        err < tol
    end
    @test begin
        fqt = transpose(cheb2quasi(fa))
        err = norm(range(fqt, 2) - [2, 4], Inf)
        tol = 10 * vscale(cheb2quasi(fa)) * eps()
        err < tol
    end
    @test begin
        fat = transpose(fa)
        rat = range(fat, 1)
        err = norm(feval(rat, x) - permutedims(t_range_r_exact(x)), Inf)
        tol = 10 * vscale(rat) * eps()
        err < tol
    end

    # Dimension >= 3 input.
    @test iszero(range(f, 3))
end

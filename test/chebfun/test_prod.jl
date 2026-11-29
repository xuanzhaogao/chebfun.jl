# Port of tests/chebfun/test_prod.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun/prod" begin
    pref = chebfunpref()
    tol = 100 * eps()

    f = chebfun(x -> x + 2, pref)

    # Scalar-valued.
    # needs arith: log
    @test_broken abs(prod(f) - 27 * exp(-2)) < tol
    # needs struct: transpose; arith: log
    @test_broken abs(prod(transpose(f)) - 27 * exp(-2)) < tol

    # Array-valued, continuous dimension.
    # needs core: horzcat; arith: log
    @test_broken begin
        fa = [f f]
        norm(abs.(prod(fa) - [27*exp(-2) 27*exp(-2)]), Inf) < tol
    end
    # needs core: horzcat; arith: log
    @test_broken begin
        fa = [f f]
        isequal(prod(fa), prod(fa, 1))
    end

    # Array-valued, continuous dimension, transposed.
    # needs struct: transpose; core: horzcat; arith: log
    @test_broken begin
        fa = [f f]
        norm(abs.(prod(transpose(fa)) - [27 * exp(-2), 27 * exp(-2)]), Inf) < tol
    end
    # needs struct: transpose; core: horzcat; arith: log
    @test_broken begin
        fa = [f f]
        isequal(prod(transpose(fa)), prod(transpose(fa), 2))
    end

    # Quasimatrix, continuous dimension.
    # needs struct: cheb2quasi; core: horzcat; arith: log
    @test_broken begin
        fq = cheb2quasi([f f])
        norm(abs.(prod(fq) - [27*exp(-2) 27*exp(-2)]), Inf) < tol
    end
    # needs struct: cheb2quasi; core: horzcat; arith: log
    @test_broken begin
        fq = cheb2quasi([f f])
        isequal(prod(fq), prod(fq, 1))
    end

    # Quasimatrix, continuous dimension, transposed.
    # needs struct: cheb2quasi, transpose; core: horzcat; arith: log
    @test_broken begin
        fq = cheb2quasi([f f])
        norm(abs.(prod(transpose(fq)) - [27 * exp(-2), 27 * exp(-2)]), Inf) < tol
    end
    # needs struct: cheb2quasi, transpose; core: horzcat; arith: log
    @test_broken begin
        fq = cheb2quasi([f f])
        isequal(prod(transpose(fq)), prod(transpose(fq), 2))
    end

    f = chebfun(x -> x, pref)

    # Array-valued, discrete dimension.
    # needs core: horzcat; struct: cheb2quasi; arith: times, power
    @test_broken begin
        fa = [f f]
        pfa2 = prod(fa, 2)
        !pfa2.isTransposed && norm(f .^ 2 - pfa2, Inf) < tol
    end

    # Array-valued, discrete dimension, transposed.
    # needs struct: transpose, cheb2quasi; core: horzcat; arith: power
    @test_broken begin
        fa = [f f]
        pfat2 = prod(transpose(fa), 1)
        pfat2.isTransposed && norm(transpose(f) .^ 2 - pfat2, Inf) < tol
    end

    # Quasimatrix, discrete dimension.
    # needs struct: cheb2quasi; core: horzcat; arith: power
    @test_broken begin
        fq = cheb2quasi([f f])
        pfq2 = prod(fq, 2)
        !pfq2.isTransposed && norm(f .^ 2 - pfq2, Inf) < tol
    end

    # Quasimatrix, discrete dimension, transposed.
    # needs struct: transpose, cheb2quasi; core: horzcat; arith: power
    @test_broken begin
        fa = [f f]
        pfat2 = prod(transpose(fa), 1)
        fq = cheb2quasi(fa)
        pfqt2 = prod(transpose(fq), 1)
        pfat2.isTransposed && norm(transpose(f) .^ 2 - pfqt2, Inf) < tol
    end
end

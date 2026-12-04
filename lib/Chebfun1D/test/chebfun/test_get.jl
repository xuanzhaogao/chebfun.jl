# Port of tests/chebfun/test_get.m
#
# MATLAB cell arrays are Matrix{Any} in the Julia port.
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using ChebfunCore: mnorm
using SpecialFunctions: gamma

@testset "chebfun/get" begin
    iscell(c) = c isa AbstractMatrix{Any}
    isnumeric(c) = c isa AbstractArray{<:Number}

    fs1 = chebfun(x -> sin(x), [-1, 1])
    fs2 = chebfun(x -> cos(x), [-1, 0, 1])
    fa1 = chebfun(x -> [sin(x) cos(x)], [-1, 1])
    fa2 = chebfun(x -> [sin(x) cos(x)], [-1, 0, 1])
    fq1 = Chebfun1D.cheb2quasi(fa1)
    fq2 = Chebfun1D.cheb2quasi(fa2)
    fq3 = [fs1 fs2]

    # Test SIMPLEVEL = 2.
    c = get(fs1, "coeffs")
    @test isnumeric(c) && (size(c, 2) == 1)
    c = get(fs2, "coeffs")
    @test iscell(c) && isequal(size(c), (2, 1))
    c = get(fa1, "coeffs")
    @test isnumeric(c) && (size(c, 2) == 2)
    c = get(fa2, "coeffs")
    @test iscell(c) && isequal(size(c), (2, 2))
    c = get(fq1, "coeffs")
    @test isnumeric(c) && (size(c, 2) == 2)
    c = get(fq2, "coeffs")
    @test iscell(c) && isequal(size(c), (2, 2))
    c = get(fq3, "coeffs")
    @test iscell(c) && isequal(size(c), (1, 2)) &&
          iscell(c[1]) && isequal(size(c[1]), (1, 1)) &&
          iscell(c[2]) && isequal(size(c[2]), (2, 1))

    # Test SIMPLEVEL = 1.
    c = get(fs1, "coeffs", 1)
    @test iscell(c) && isequal(size(c), (1, 1))
    c = get(fs2, "coeffs", 1)
    @test iscell(c) && isequal(size(c), (2, 1))
    c = get(fa1, "coeffs", 1)
    @test iscell(c) && isequal(size(c), (1, 2))
    c = get(fa2, "coeffs", 1)
    @test iscell(c) && isequal(size(c), (2, 2))
    c = get(fq1, "coeffs", 1)
    @test iscell(c) && isequal(size(c), (1, 2))
    c = get(fq2, "coeffs", 1)
    @test iscell(c) && isequal(size(c), (2, 2))
    c = get(fq3, "coeffs", 1)
    @test iscell(c) && isequal(size(c), (1, 2)) &&
          iscell(c[1]) && isequal(size(c[1]), (1, 1)) &&
          iscell(c[2]) && isequal(size(c[2]), (2, 1))

    # Test SIMPLEVEL = 0.
    c = get(fs1, "coeffs", 0)
    @test iscell(c) && isequal(size(c), (1, 1)) &&
          iscell(c[1]) && isequal(size(c[1]), (1, 1))
    c = get(fs2, "coeffs", 0)
    @test iscell(c) && isequal(size(c), (1, 1)) &&
          iscell(c[1]) && isequal(size(c[1]), (2, 1))
    c = get(fa1, "coeffs", 0)
    @test iscell(c) && isequal(size(c), (1, 2)) &&
          iscell(c[1]) && isequal(size(c[1]), (1, 1)) &&
          iscell(c[2]) && isequal(size(c[2]), (1, 1))
    c = get(fa2, "coeffs", 0)
    @test iscell(c) && isequal(size(c), (1, 2)) &&
          iscell(c[1]) && isequal(size(c[1]), (2, 1)) &&
          iscell(c[2]) && isequal(size(c[2]), (2, 1))
    c = get(fq1, "coeffs", 0)
    @test iscell(c) && isequal(size(c), (1, 2)) &&
          iscell(c[1]) && isequal(size(c[1]), (1, 1)) &&
          iscell(c[2]) && isequal(size(c[2]), (1, 1))
    c = get(fq2, "coeffs", 0)
    @test iscell(c) && isequal(size(c), (1, 2)) &&
          iscell(c[1]) && isequal(size(c[1]), (2, 1)) &&
          iscell(c[2]) && isequal(size(c[2]), (2, 1))
    c = get(fq3, "coeffs", 0)
    @test iscell(c) && isequal(size(c), (1, 2)) &&
          iscell(c[1]) && isequal(size(c[1]), (1, 1)) &&
          iscell(c[2]) && isequal(size(c[2]), (2, 1))

    # Check behavior for row CHEBFUNs.  (SIMPLEVEL = 2 only.)
    c = get(transpose(fs1), "coeffs")
    @test isnumeric(c) && (size(c, 1) == 1)
    c = get(transpose(fs2), "coeffs")
    @test iscell(c) && isequal(size(c), (1, 2))
    c = get(transpose(fa1), "coeffs")
    @test isnumeric(c) && (size(c, 1) == 2)
    c = get(transpose(fa2), "coeffs")
    @test iscell(c) && isequal(size(c), (2, 2))
    c = get(transpose(fq1), "coeffs")
    @test isnumeric(c) && (size(c, 1) == 2)
    c = get(transpose(fq2), "coeffs")
    @test iscell(c) && isequal(size(c), (2, 2))
    c = get(transpose(fq3), "coeffs")
    @test iscell(c) && isequal(size(c), (2, 1)) &&
          iscell(c[1]) && isequal(size(c[1]), (1, 1)) &&
          iscell(c[2]) && isequal(size(c[2]), (2, 1))

    # Check getting of delta functions.  (dirac and plus are ported by the
    # struct and arith groups.)
    @testset "deltas" begin
        x = chebfun(x -> x)
        fd1 = fs1 + Chebfun1D.dirac(x)
        fd2 = fs2 + Chebfun1D.dirac(x - 0.5) + Chebfun1D.dirac(x + 0.5)
        fd3 = [fd1 fd2]
        c = get(fd1, "deltas")
        @test mnorm(c - [0; 1;;], Inf) < 5 * eps()
        c = get(fd2, "deltas")
        @test mnorm(c - [-0.5 0.5; 1 1], Inf) < 5 * eps()
        c = get(fd3, "deltas")
        @test iscell(c) && isequal(size(c), (1, 2)) &&
              (mnorm(c[1] - [0; 1;;], Inf) < 5 * eps()) &&
              (mnorm(c[2] - [-0.5 0.5; 1 1], Inf) < 5 * eps())
    end

    # Check getting of exponents.
    # (MATLAB's gamma is Inf at the non-positive integers; Julia's throws.)
    mgamma(x) = (x <= 0 && isinteger(x)) ? Inf : gamma(x)
    fse1 = chebfun(x -> 1 / (x + 2), [-2, 2], "exps", [-1, 0])
    fse2 = chebfun(mgamma, [-2, -1, 0, 2], "exps", [-1, -1, -1, -1, -1, 0])
    fqe1 = [fse2 fse2]
    fqe2 = [fse1 fse2]

    exps = get(fse1, "exponents")
    @test isequal(exps, [-1.0, 0.0])
    exps = get(fse1, "exponents", 1)
    @test iscell(exps) && isequal(size(exps), (1, 1))
    exps = get(fse1, "exponents", 0)
    @test iscell(exps) && isequal(size(exps), (1, 1)) &&
          iscell(exps[1]) && isequal(size(exps[1]), (1, 1))
    exps = get(fse2, "exponents")
    @test isequal(exps, [-1.0 -1; -1 -1; -1 0])
    exps = get(fse2, "exponents", 1)
    @test iscell(exps) && isequal(size(exps), (3, 1))
    exps = get(fqe1, "exponents")
    @test iscell(exps) && isequal(size(exps), (3, 2))
    exps = get(fqe2, "exponents")
    @test iscell(exps) && isequal(size(exps), (1, 2)) &&
          iscell(exps[1]) && isequal(size(exps[1]), (1, 1)) &&
          iscell(exps[2]) && isequal(size(exps[2]), (3, 1))
end

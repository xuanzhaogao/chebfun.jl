# Port of tests/chebfun/test_nodots.m
#
# MATLAB evaluates function handles and strings on whole vectors, so `x*x`,
# `x/(2+x)` and `x^2` (no dots) only work because vectorCheck vectorises
# them.  Plain Julia functions and string inputs are evaluated pointwise;
# the vectorCheck path is exercised by extra checks with VecOps.
# The undotted operators on chebfuns (mtimes, mrdivide, mpower, owned by the
# arith/linalg groups) must agree with the dotted ones.
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random

@testset "chebfun/nodots" begin
    pref = chebfunpref()

    ## Scalar-valued functions

    x = chebfun("x")
    tol = 1e-14

    @testset "x*x" begin
        a = x * x
        b = chebfun(x -> x * x)
        c = chebfun("x*x")
        @test norm(a - b) + norm(a - c) < tol
    end

    @testset "x/(2+x)" begin
        a = x / (2 + x)
        b = chebfun(x -> x / (2 + x))
        c = chebfun("x/(2+x)")
        @test norm(a - b) + norm(a - c) < tol
    end

    @testset "x^2" begin
        a = x^2
        b = chebfun(x -> x^2)
        c = chebfun("x^2")
        @test norm(a - b) + norm(a - c) < tol
    end

    # (Extra checks: the undotted ops as vectorised VecOps, which fail on a
    # vector, as MATLAB's handles do, and must be repaired by vectorCheck.)
    @testset "vectorCheck of undotted VecOps" begin
        for op in (x -> x * x, x -> x / (2 + x), x -> x^2)
            @test norm(chebfun(op) - chebfun(VecOp(op))) < tol
        end
    end

    ## Vector-valued functions

    x = chebfun("x")
    x = [x x]
    tol = 1e-14

    @testset "[x x]*[x x]" begin
        a = x * x
        b = x .* x
        @test norm(a - b) < tol
    end

    @testset "[x x]/(2+[x x])" begin
        a = x / (2 + x)
        b = x ./ (2 .+ x)
        @test norm(a - b) < tol
    end

    @testset "[x x]^2" begin
        a = x^2
        b = x .^ 2
        @test norm(a - b) < tol
    end

    ## Test vectorcheck 'off' option

    # MATLAB: chebfun('x*x', 'vectorcheck', 'off') evaluates x*x on a column
    # vector and throws 'MATLAB:innerdim'.  String inputs are evaluated
    # pointwise in Julia, so the equivalent is a vectorised op (VecOp) that
    # is not elementwise: with the vector check off, its Vector*Vector product
    # throws a MethodError instead of being repaired.
    @test_throws MethodError chebfun(VecOp(x -> x * x), "vectorcheck", "off")
end

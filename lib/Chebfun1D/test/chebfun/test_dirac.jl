# Tests for @chebfun/dirac.m and @chebfun/jump.m (there are no MATLAB test
# files; reference values from MATLAB R2025a).
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/dirac" begin
    x = chebfun(x -> x)

    # A simple root: delta of strength 1/|f'(0)| = 1/3.
    d = dirac(sin(3x))
    D = get(d, "deltas")
    @test size(D) == (2, 1) && abs(D[1]) < 1e-15 && abs(D[2] - 1 / 3) < 1e-15
    @test isdelta(d) && !issing(d)

    # Two roots, unit strengths:
    @test sum(dirac(x .^ 2 - 0.25)) ≈ 2 atol = 1e-14

    # A root at the end point of the domain: half strength, infinite value.
    y = chebfun(x -> x, [0, 2])
    d = dirac(y - 2)
    @test get(d, "deltas") == reshape([2.0, 0.5], 2, 1)
    @test d.pointValues == reshape([0.0, Inf], 2, 1)

    # Derivative of a delta function:  (MATLAB: [0.25; 0; 0.5])
    d = dirac(2x - 0.5, 1)
    D = get(d, "deltas")
    @test size(D) == (3, 1) && norm(vec(D) - [0.25, 0, 0.5], Inf) < 1e-15

    # No roots: the zero CHEBFUN.
    d = dirac(chebfun(exp))
    @test !isdelta(d) && iszero(d)

    # Array-valued input: a quasimatrix.
    d = dirac(chebfun(x -> [x - 0.5, x + 0.5]))
    @test isQuasi(d) && numColumns(d) == 2
    @test get(extractColumns(d, 1), "deltas") == reshape([0.5, 1.0], 2, 1)

    # Errors:
    @test_throws ChebfunError dirac(x, -1)
    @test_throws ChebfunError dirac(x .^ 2)   # double root
end

@testset "chebfun/jump" begin
    x = chebfun(x -> x)
    @test jump(sign(x), 0) == 2
    f = chebfun(Any[x -> x^2, x -> x^2 + 1], [-1, 0.3, 1])
    @test abs(jump(f, 0.3, 0.5) - 0.5) < 1e-15
    @test jump(chebfun(sin), 0.2) == 0
end

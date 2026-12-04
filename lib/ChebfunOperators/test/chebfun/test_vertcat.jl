# Port of tests/chebfun/test_vertcat.m
#
# Vertical concatenation of column CHEBFUNs produces a CHEBMATRIX, which is
# ported with the chebop component; those checks run once it exists.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra
using Chebfun1D: numColumns

@testset "chebfun/vertcat" begin
    pref = chebfunpref()
    x = chebfun("x", pref)
    xt = x'

    if isdefined(ChebfunOperators, :chebmatrix)
        # [CHEBFUN ; DOUBLE]
        f = [x; 1]
        @test f isa ChebfunOperators.ChebMatrix && all(size(f.blocks) .== (2, 1)) &&
              f.blocks[2, 1] isa Number

        # [CHEBFUN ; CHEBFUN]
        f = [x; x]
        @test f isa ChebfunOperators.ChebMatrix && all(size(f.blocks) .== (2, 1)) &&
              f.blocks[2, 1] isa ChebFun

        # Cast double to CHEBFUN
        f = [x 1; x 1]
        @test f isa ChebfunOperators.ChebMatrix && all(size(f.blocks) .== (2, 2)) &&
              f.blocks[2, 1] isa ChebFun && f.blocks[1, 2] isa ChebFun

        # Array-valued CHEBFUN
        f = [x x; x x]
        @test f isa ChebfunOperators.ChebMatrix && all(size(f.blocks) .== (2, 2)) &&
              f.blocks[2, 1] isa ChebFun && f.blocks[1, 2] isa ChebFun

        # Quasimatrix
        f = [x abs(x); x x]
        @test f isa ChebfunOperators.ChebMatrix && all(size(f.blocks) .== (2, 2)) &&
              f.blocks[2, 1] isa ChebFun && f.blocks[1, 2] isa ChebFun
    end

    # Row CHEBFUNs:
    f = [xt; xt]
    @test f isa ChebFun && numColumns(f) == 2

    # Incorrect transpose state:
    ok = try
        [x; xt]
        false
    catch
        true
    end
    @test ok

    # #1234
    if isdefined(ChebfunOperators, :chebmatrix)
        f = [x; [0, 0]]
        @test f isa ChebfunOperators.ChebMatrix && all(size(f.blocks) .== (3, 1))
    end
end

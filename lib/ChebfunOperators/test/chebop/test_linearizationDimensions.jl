# Port of tests/chebop/test_linearizationDimensions.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/linearizationDimensions" begin
    # Test that we get the correct dimensions when
    # linearizing parameter dependent problems. CF #1176.

    ## Example 1
    L = chebop((x, u, v) -> u + v)
    LL = linop(L); LLB = LL.blocks
    # Should expect both blocks to be OPERARTORBLOCK, since no variable gets
    # differentiated or integrated.
    @test LLB[1] isa OperatorBlock && LLB[2] isa OperatorBlock

    ## Example 2:
    L = chebop((x, u) -> u[1] + u[2])
    LL = linop(L); LLB = LL.blocks
    # Should expect both blocks to be OPERARTORBLOCK, since no variable gets
    # differentiated or integrated.
    @test LLB[1] isa OperatorBlock && LLB[2] isa OperatorBlock

    ## Example 3:
    L = chebop((x, u, v) -> diff(u) + v)
    LL = linop(L); LLB = LL.blocks
    # Should expect both the first block to be an OPERATORBLOCK, the second to be a
    # chebfun.
    @test LLB[1] isa OperatorBlock && LLB[2] isa ChebFun
    ## Example 4:
    L = chebop((x, u, v) -> u + diff(v))
    LL = linop(L); LLB = LL.blocks
    # Here, we should expect both the first block to be an OPERATORBLOCK, the second
    # to be a chebfun.
    @test LLB[1] isa ChebFun && LLB[2] isa OperatorBlock
    ## Example 5:
    L = chebop((x, u, v) -> diff(u) + diff(v))
    LL = linop(L); LLB = LL.blocks
    # Here, we should expect both blocks to be an OPERATORBLOCK.
    @test LLB[1] isa OperatorBlock && LLB[2] isa OperatorBlock
    ## Example 6:
    L = chebop((x, u, v) -> [u + diff(v); diff(u) + v])
    LL = linop(L); LLB = LL.blocks
    # Here, we should expect both the first block to be an operatorBlock, the second
    # to be a chebfun.
    @test LLB[1, 1] isa OperatorBlock && LLB[2, 1] isa OperatorBlock &&
          LLB[1, 2] isa OperatorBlock && LLB[2, 2] isa OperatorBlock

    ## Example 7 -- more than two variables
    L = chebop((x, u, v, w) -> u + diff(v) + w)
    LL = linop(L); LLB = LL.blocks
    # Here, we should expect both the first block to be an operatorBlock, the second
    # to be a chebfun.
    @test LLB[1] isa ChebFun && LLB[2] isa OperatorBlock &&
          LLB[3] isa ChebFun

    ## Example 8 -- more than two variables
    L = chebop((x, u, v, w) -> [u + diff(v) + w; u + v + diff(w)])
    LL = linop(L); LLB = LL.blocks
    # Here, we should expect both the first block to be an operatorBlock, the second
    # to be a chebfun.
    @test LLB[1, 1] isa ChebFun && LLB[2, 1] isa ChebFun &&
          LLB[1, 2] isa OperatorBlock && LLB[2, 2] isa OperatorBlock &&
          LLB[1, 3] isa OperatorBlock && LLB[2, 3] isa OperatorBlock
end

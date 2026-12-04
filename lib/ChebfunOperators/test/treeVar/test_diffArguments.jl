# Port of tests/treeVar/test_diffArguments.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

# Converting functions with more complicated arguments inside the diff
# method should throw an error (see #2191).
function _test_diffArguments_id(f)
    try
        f()
    catch ME
        return ME isa ChebfunError ? ME.identifier : string(typeof(ME))
    end
    return ""
end

@testset "treeVar/diffArguments" begin
    dom = [-1, 4]
    x = chebfun(x -> x, dom)
    id = "CHEBFUN:TREEVAR:diff:diffArguments"
    @test _test_diffArguments_id(() -> treeVar_toFirstOrder(u -> diff(-u) + u, 0, dom)) == id
    @test _test_diffArguments_id(() -> treeVar_toFirstOrder(u -> diff(2 * u) + u, 0, dom)) == id
    @test _test_diffArguments_id(() -> treeVar_toFirstOrder(u -> diff(2 * u, 2) + u, 0, dom)) == id
    @test _test_diffArguments_id(() -> treeVar_toFirstOrder(u -> diff(x .* u) + u, 0, dom)) == id
    @test _test_diffArguments_id(() -> treeVar_toFirstOrder(u -> diff(u + 5, 2) + u, 0, dom)) == id
end

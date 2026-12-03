# Port of tests/treeVar/test_plotTree.m
using Chebfun, Test
include("../setup.jl")
using .ChebfunPlotsExt: RecipesBase

# Do TREEVAR computations, check that PLOTTREE works (computes the layout;
# the plot itself is a RecipesBase recipe, applied here without a backend).
function _test_plotTree_doesNotCrash(fn)
    try
        fn()
        return true
    catch
        return false
    end
end

@testset "treeVar/plotTree" begin
    # Basic computation:
    u = treeVar()
    v = cos(u)
    w = sin(u)
    t = v + w
    # Call both the static and the recipe version of the plotting methods.
    @test _test_plotTree_doesNotCrash(() -> treeVar_plotTree(t.tree))
    @test _test_plotTree_doesNotCrash(() -> RecipesBase.apply_recipe(Dict{Symbol,Any}(), t))
    # Introducing differentiation
    u = treeVar()
    myfun = u -> 2 + diff(u, 2)
    s = myfun(u)
    @test _test_plotTree_doesNotCrash(() -> treeVar_plotTree(s.tree))
    @test _test_plotTree_doesNotCrash(() -> RecipesBase.apply_recipe(Dict{Symbol,Any}(), s))
    # The layout: the root at the top in the middle.
    p = treeVar_plotTree(s.tree)
    @test p.x[1] == 0.5 && p.labels[1] == "plus"
    @test length(p.x) == 5 && length(p.edges) == 4
end

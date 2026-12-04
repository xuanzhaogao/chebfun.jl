# Port of tests/treeVar/test_printTree.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

# Do TREEVAR computations, check that print and printTree work.
function _test_printTree_doesNotCrash(fn)
    try
        fn()
        return true
    catch
        return false
    end
end

@testset "treeVar/printTree" begin
    # Basic computation:
    u = treeVar()
    v = cos(u)
    w = sin(u)
    t = v + w
    # Call both static and non-static versions of the method
    @test _test_printTree_doesNotCrash(() -> treeVar_printTree(t.tree))
    @test _test_printTree_doesNotCrash(() -> print(t))
    # Introducing differentiation
    u = treeVar()
    myfun = u -> 2 + diff(u, 2)
    t = myfun(u)
    @test _test_printTree_doesNotCrash(() -> treeVar_printTree(t.tree))
    @test _test_printTree_doesNotCrash(() -> print(t))
    # (Outputs as in MATLAB R2025a.)
    @test print(t) == "plus\tdiffOrder: [2]\n  |--numerical \tValue: 2.00\n  |--diff\tdiffOrder: [2]\n     |--u\tdiffOrder: [0]\n     |--numerical \tValue: 2.00\n"
    u = treeVar([1, 0, 0], [0, 1])
    v = treeVar([0, 1, 0], [0, 1])
    w = treeVar([0, 0, 1], [0, 1])
    t = cos(u) .* diff(v, 2) + 3.5 * w - diff(w, 12)
    @test print(t) == "minus\tdiffOrder: [0   2  12]\n  |--plus\tdiffOrder: [0  2  0]\n  |  |--times\tdiffOrder: [0  2  0]\n  |  |  |--cos\tdiffOrder: [0  0  0]\n  |  |  |  |--u1\tdiffOrder: [0  0  0]\n  |  |  |--diff\tdiffOrder: [0  2  0]\n  |  |     |--u2\tdiffOrder: [0  0  0]\n  |  |     |--numerical \tValue: 2.00\n  |  |--times\tdiffOrder: [0  0  0]\n  |     |--numerical \tValue: 3.50\n  |     |--u3\tdiffOrder: [0  0  0]\n  |--diff\tdiffOrder: [0   0  12]\n     |--u3\tdiffOrder: [0  0  0]\n     |--numerical \tValue: 12.00\n"
end

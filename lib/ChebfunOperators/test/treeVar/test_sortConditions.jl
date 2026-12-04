# Port of tests/treeVar/test_sortConditions.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

# The identifier of the error thrown by f() ("" if none).
function _test_sortConditions_errid(f)
    try
        f()
    catch ME
        return ME isa ChebfunError ? ME.identifier : string(typeof(ME))
    end
    return ""
end

@testset "treeVar/sortConditions" begin
    dom = [0.4, 2]

    # First order scalar IVP
    icFun = u -> u
    @test treeVar_sortConditions(icFun, dom, 1) == [1]
    # Second order scalar IVP, increasing order
    icFun = u -> [u; diff(u)]
    @test treeVar_sortConditions(icFun, dom, 2) == [1, 2]
    # Second order scalar IVP, decreasing order
    icFun = u -> [diff(u); u]
    @test treeVar_sortConditions(icFun, dom, 2) == [2, 1]
    # Sixth order scalar IVP, increasing order
    icFun = u -> [diff(u, 0); diff(u, 1); diff(u, 2); diff(u, 3); diff(u, 4); diff(u, 5)]
    @test treeVar_sortConditions(icFun, dom, 6) == collect(1:6)
    # Sixth order scalar IVP, arbitrary order
    icFun = u -> [diff(u, 2); diff(u, 4); diff(u, 5); diff(u, 0); diff(u, 1); diff(u, 3)]
    @test treeVar_sortConditions(icFun, dom, 6) == [4, 5, 1, 6, 2, 3]
    # First order coupled IVP, two variables, increasing order
    icFun = (u, v) -> [u; v]
    @test treeVar_sortConditions(icFun, dom, [1, 1]) == [1, 2]
    # First order coupled IVP, two variables, decreasing order
    icFun = (u, v) -> [v; u]
    @test treeVar_sortConditions(icFun, dom, [1, 1]) == [2, 1]
    # Second order coupled IVP, two variables, increasing order
    icFun = (u, v) -> [u; diff(u); v; diff(v)]
    @test treeVar_sortConditions(icFun, dom, [2, 2]) == [1, 2, 3, 4]
    # Second order coupled IVP, two variables, arbitrary order
    icFun = (u, v) -> [u; diff(v); diff(u); v]
    @test treeVar_sortConditions(icFun, dom, [2, 2]) == [1, 3, 4, 2]
    # Fourth order coupled IVP, four variables, arbitrary order
    icFun = (u, v, w, y) -> [diff(u, 3); diff(w, 3); w; diff(u, 2);
                             diff(v, 3); diff(v, 2); diff(w); y;
                             diff(u); diff(y, 2); diff(v); v;
                             diff(y, 1); diff(y, 3); u; diff(w, 2)]
    correct = [15, 9, 4, 1, 12, 11, 6, 5, 3, 7, 16, 2, 8, 13, 10, 14]
    @test treeVar_sortConditions(icFun, dom, [4, 4, 4, 4]) == correct
    # Second order coupled IVP, two variables, arbitrary order, CHEBMATRIX syntax
    icFun = u -> [u[1]; diff(u[2]); diff(u[1]); u[2]]
    @test treeVar_sortConditions(icFun, dom, [2, 2]) == [1, 3, 4, 2]
    # Fourth order coupled IVP, four variables, arbitrary order, CHEBMATRIX syntax
    icFun = u -> [diff(u[1], 3); diff(u[3], 3); u[3]; diff(u[1], 2);
                  diff(u[2], 3); diff(u[2], 2); diff(u[3]); u[4];
                  diff(u[1]); diff(u[4], 2); diff(u[2]); u[2];
                  diff(u[4], 1); diff(u[4], 3); u[1]; diff(u[3], 2)]
    @test treeVar_sortConditions(icFun, dom, [4, 4, 4, 4]) == correct

    # Unsupported format, multiplying unknown function
    icFun = (x, u) -> 5 * u - 1
    @test _test_sortConditions_errid(() -> treeVar_sortConditions(icFun, dom, 1)) ==
          "CHEBFUN:TREEVAR:sortConditions:unsupportedCondition"
    # Unsupported format, multiplying derivative of unknown function
    icFun = (x, u) -> 5 * diff(u) - 1
    @test _test_sortConditions_errid(() -> treeVar_sortConditions(icFun, dom, 1)) ==
          "CHEBFUN:TREEVAR:sortConditions:unsupportedCondition"
    # Unsupported format, unknown function appears twice
    icFun = (x, u) -> u + diff(u)
    @test _test_sortConditions_errid(() -> treeVar_sortConditions(icFun, dom, 2)) ==
          "CHEBFUN:TREEVAR:sortConditions:unsupportedCondition"
    # Unsupported format, unknown function appears twice, system
    icFun = (x, u, v) -> u + diff(u)
    @test _test_sortConditions_errid(() -> treeVar_sortConditions(icFun, dom, 2)) ==
          "CHEBFUN:TREEVAR:sortConditions:unsupportedCondition"
    # Unsupported format, coupled conditions
    icFun = (x, u, v) -> u + diff(v)
    @test _test_sortConditions_errid(() -> treeVar_sortConditions(icFun, dom, [1, 2])) ==
          "CHEBFUN:TREEVAR:sortConditions:nonSeparated"
    # Unsupported format, two conditions on same variable
    icFun = u -> [u - 1; u - 2]
    @test _test_sortConditions_errid(() -> treeVar_sortConditions(icFun, dom, 2)) ==
          "CHEBFUN:TREEVAR:sortConditions:multipleConditionsSameVariable"
    # Unsupported format, specify values of a too high order derivative
    icFun = y -> [y - 1; diff(y, 2)]
    @test _test_sortConditions_errid(() -> treeVar_sortConditions(icFun, dom, 2)) ==
          "CHEBFUN:TREEVAR:sortConditions:tooHighOrderCondition"
    # Unsupported format, need to specify values of solution and all derivs.
    icFun = y -> [y - 1; diff(y, 2)]
    @test _test_sortConditions_errid(() -> treeVar_sortConditions(icFun, dom, 3)) ==
          "CHEBFUN:TREEVAR:sortConditions:missingConditions"
    # Unsupported format, not many enough derivative values specified:
    icFun = y -> [y - 1; diff(y)]
    @test _test_sortConditions_errid(() -> treeVar_sortConditions(icFun, dom, 3)) ==
          "CHEBFUN:TREEVAR:sortConditions:missingConditions"
    # Unsupported format, two conditions on same variable
    icFun = (u, v) -> [u - 1; v - 2; diff(u) - 2; v - 3]
    @test _test_sortConditions_errid(() -> treeVar_sortConditions(icFun, dom, [2, 1])) ==
          "CHEBFUN:TREEVAR:sortConditions:multipleConditionsSameVariable"
    # Unsupported format, specify values of a too high order derivative
    icFun = (u, v) -> [u - 1; diff(v, 2); diff(u); v - 3]
    @test _test_sortConditions_errid(() -> treeVar_sortConditions(icFun, dom, [2, 2])) ==
          "CHEBFUN:TREEVAR:sortConditions:tooHighOrderCondition"
    # Unsupported format, need to specify values of solution and all derivs.
    icFun = (u, v) -> [u - 1; diff(v, 2); diff(v); diff(u, 2)]
    @test _test_sortConditions_errid(() -> treeVar_sortConditions(icFun, dom, [3, 3])) ==
          "CHEBFUN:TREEVAR:sortConditions:missingConditions"
    # Unsupported format, not many enough derivative values specified:
    icFun = (u, v) -> [u - 1; diff(u); diff(v); v - 3]
    @test _test_sortConditions_errid(() -> treeVar_sortConditions(icFun, dom, [3, 3])) ==
          "CHEBFUN:TREEVAR:sortConditions:missingConditions"
end

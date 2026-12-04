# Port of tests/treeVar/test_bivariate.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "treeVar/bivariate" begin
    # Generates a number of functions that we convert to first order format,
    # evaluates them, and checks that they match the expected results.
    dom = [0, 2]
    rhs = 3.2
    alp = 2
    # Arguments we eventually evaluate the functions at:
    tArg = 1
    uArg = [0.4, 0.2]
    sArg = 2
    # List of methods that we want to test (with their MATLAB meaning on
    # doubles):
    testMethods = [(minus, -), (plus, +), (power, ChebfunCore.mpower), (rdivide, /),
                   (times, *), (mrdivide, /), (mtimes, *)]
    errors = zeros(length(testMethods))
    for mCounter in 1:length(testMethods)-2
        method, dmethod = testMethods[mCounter]
        myFun = u -> diff(u, 2) + diff(u) + alp * method(u, diff(u))
        # Convert MYFUN to first order system:
        anonFun = treeVar_toFirstOrder(myFun, rhs, dom)[1]
        # The correct first order reformulation of MYFUN:
        correctFun = (t, u) -> [u[2]; rhs - u[2] - alp * dmethod(u[1], u[2])]
        errors[mCounter] = norm(anonFun(tArg, uArg) - correctFun(tArg, uArg))
    end
    for mCounter in length(testMethods)-1:length(testMethods)
        method, dmethod = testMethods[mCounter]
        myFun = u -> diff(u, 2) + diff(u) + alp * method(u, sArg)
        anonFun = treeVar_toFirstOrder(myFun, rhs, dom)[1]
        correctFun = (t, u) -> [u[2]; rhs - u[2] - alp * dmethod(u[1], sArg)]
        errors[mCounter] = norm(anonFun(tArg, uArg) - correctFun(tArg, uArg))
    end
    for k in eachindex(errors)
        @test errors[k] < 10 * eps()
    end
end

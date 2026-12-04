# Port of tests/treeVar/test_toFirstOrder.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

# The identifier of the error thrown by f() ("" if none).
function _test_toFirstOrder_errid(f)
    try
        f()
    catch ME
        return ME isa ChebfunError ? ME.identifier : string(typeof(ME))
    end
    return ""
end

@testset "treeVar/toFirstOrder" begin
    dom = [-1, 4]
    x = chebfun(x -> x, dom)
    tol = 5e-14

    # Simple test.  We have the expression 5*(diff(u, 2) + 3*u), so expect the
    # first order system to be u'(1) = u(2), u'(2) = -3*u(1).
    myfun = u -> 5 * (diff(u, 2) + 3 * u)
    rhs = 0
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    @test norm(anonFun(1, [2, 1]) - [1; -6]) < tol
    @test idx == [1]
    @test all(domOut .== dom)
    @test norm(coeffs[1] - 5) < tol
    # (In MATLAB this check is overwritten by problem 5.)
    @test all(diffOrders .== 2)

    # Try with variables in the anonymous function.  Expect u'(1) = u(2),
    # u'(2) = rhs/3.5 - alpha*u(1).
    alpha = 4
    myfun = u -> 3.5 * (diff(u, 2) + alpha * u)
    rhs = 5
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    @test norm(anonFun(1, [2, 1]) - [1; 5 / 3.5 - 4 * 2]) < tol
    @test idx == [1]
    @test all(domOut .== dom)
    @test norm(coeffs[1] - 3.5) < tol
    @test all(diffOrders .== 2)

    # Try with a CHEBFUN in the anonymous function:
    myfun = u -> 5 * ((x + 1) .* diff(u, 2) + u)
    rhs = -5
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    # Expect this to be [u(2); (-5-5*u(1))/(5*(x(-.5)+1))] = [1; -6]
    @test norm(anonFun(-0.5, [2, 1]) - [1; -6]) < tol
    @test idx == [1]
    @test all(domOut .== dom)
    @test norm(coeffs[1] - 5 * (x + 1)) < tol
    @test all(diffOrders .== 2)

    # Another expression with a CHEBFUN in the expression
    myfun = u -> diff(u, 2) + 2 * sin(x) .* u
    rhs = cos(x)
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    # Expect this to be [u(2); cos(x(.5)) - 2*sin(x(.5))*u(1)]
    @test norm(anonFun(0.5, [2, 1]) - [1; cos(x(0.5)) - 2 * (sin(x(0.5)) * 2)]) < tol
    @test idx == [1]
    @test all(domOut .== dom)
    @test norm(coeffs[1] - 1) < tol
    @test all(diffOrders .== 2)

    # Chebfun at the start
    myfun = u -> 3 * (x + 2) .* ((x + 1) .* diff(u, 2) + u)
    rhs = 0
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    # Expect this to be [u(2); -u(1))/(x(-.5)+1)] = [2; -4]
    @test norm(anonFun(-0.5, [2, 2]) - [2; -4]) < tol
    @test idx == [1]
    @test all(domOut .== dom)
    @test norm(coeffs[1] - (3 * (x + 2)) .* (x + 1)) < tol
    @test all(diffOrders .== 2)
    res = anonFun(-0.5, [2, 2])
    @test all(abs.(res - [2; -4]) .< tol)

    # Introduce breakpoints
    myfun = u -> cos(x) .* diff(u, 2) + 2 * abs(sin(pi * x)) .* u
    rhs = cos(2 * x)
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    correctFun = (x, u) -> [u[2]; (cos(2 * x) - 2 * abs(sin(pi * x)) * u[1]) / cos(x)]
    @test norm(anonFun(0.5, [2, 1]) - correctFun(0.5, [2, 1])) < tol
    @test idx == [1]
    @test norm(domOut - collect(-1.0:4.0)) < tol
    @test norm(coeffs[1] - cos(x)) < tol
    @test all(diffOrders .== 2)

    # Breakpoints, higher order derivatives
    myfun = u -> cos(x) .* diff(u, 4) + 2 * abs(sin(pi * x)) .* diff(u, 2)
    rhs = cos(2 * x)
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    correctFun = (x, u) -> [u[2]; u[3]; u[4];
                            (cos(2 * x) - 2 * abs(sin(pi * x)) * u[3]) / cos(x)]
    @test norm(anonFun(0.5, [2, 1, 3, 4]) - correctFun(0.5, [2, 1, 3, 4])) < tol
    @test idx == [1]
    @test norm(domOut - collect(-1.0:4.0)) < tol
    @test norm(coeffs[1] - cos(x)) < tol
    @test all(diffOrders .== 4)

    # Simple coupled system, first order:
    #   5*(diff(u) + 3*v) = tanh(x), cos(x)*diff(v) + sin(x).*u = 2
    myfun = (x, u, v) -> [5 * (diff(u) + 3 * v); cos(x) .* diff(v) + sin(x) .* u]
    rhs = [tanh(x); 2]
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    correctFun = (x, u) -> [tanh(x) / 5 - 3 * u[2]; (2 - sin(x) * u[1]) / cos(x)]
    evalPt = [2.4, 2.3]
    @test norm(anonFun(1, evalPt) - correctFun(1, evalPt)) < tol
    @test idx == [1, 2]
    @test all(domOut .== dom)
    @test norm(coeffs[1] - 5) + norm(coeffs[2] - cos(x)) < tol
    @test all(diffOrders .== [1, 1])

    # Simple coupled system, second order
    myfun = (x, u, v) -> [5 * (diff(u, 2) + 3 * v); cos(x) .* diff(v, 2) + sin(x) .* u]
    rhs = [tanh(x); 2]
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    correctFun = (x, u) -> [u[2]; tanh(x) / 5 - 3 * u[3]; u[4]; (2 - sin(x) * u[1]) / cos(x)]
    evalPt = [2, 1, 2.4, 2.3]
    @test norm(anonFun(1, evalPt) - correctFun(1, evalPt)) < tol
    @test idx == [1, 3]
    @test all(domOut .== dom)
    @test norm(coeffs[1] - 5) + norm(coeffs[2] - cos(x)) < tol
    @test all(diffOrders .== 2)

    # Coupled system, second order, breakpoints
    myfun = (x, u, v) -> [5 * (diff(u, 2) + 3 * v);
                          cos(x) .* diff(v, 2) + abs(sin(pi * x)) .* u]
    rhs = [tanh(x); 2]
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    correctFun = (x, u) -> [u[2]; tanh(x) / 5 - 3 * u[3]; u[4];
                            (2 - abs(sin(pi * x)) * u[1]) / cos(x)]
    evalPt = [2, 1, 2.4, 2.3]
    @test norm(anonFun(1, evalPt) - correctFun(1, evalPt)) < tol
    @test idx == [1, 3]
    @test norm(domOut - collect(-1.0:4.0)) < tol
    @test norm(coeffs[1] - 5) + norm(coeffs[2] - cos(x)) < tol
    @test all(diffOrders .== 2)

    # CHEBFUN inside the anonymous function, rather than on the RHS:
    #   5*(diff(u,2) + coth(x+5)) = -5
    myfun = u -> 5 * (diff(u, 2) + coth(x + 5))
    rhs = -5
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    correctFun = (x, u) -> [u[2]; -1 - coth(x + 5)]
    evalPt = [2.4, 2.3]
    @test norm(anonFun(1, evalPt) - correctFun(1, evalPt)) < tol
    @test idx == [1]
    @test all(domOut .== dom)
    @test norm(coeffs[1] - 5) < tol
    @test all(diffOrders .== 2)

    # Four variables, mixed derivatives, mixed order
    myfun = (x, u, v, w, y) -> [diff(y, 3) + w + diff(u);
                                7 * diff(w) + diff(v);
                                5 * (diff(u, 2) + 3 * v + coth(x + 5));
                                cos(x) .* diff(v, 2) + diff(u) - diff(y, 2)]
    rhs = [exp(x); x .^ 2; tanh(x); 2]
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    correctFun = (x, u) -> [u[2]; tanh(x) / 5 - 3 * u[3] - coth(x + 5);
                            u[4]; (2 - u[2] + u[8]) / cos(x);
                            (x^2 - u[4]) / 7;
                            u[7]; u[8]; exp(x) - u[5] - u[2]]
    evalPt = [2, 1, 2.4, 2.3, 1.2, 3.2, 5.1, 4.6]
    @test norm(anonFun(1, evalPt) - correctFun(1, evalPt)) < tol
    @test idx == [1, 3, 5, 6]
    @test norm(domOut - dom) < tol
    @test norm(coeffs[1] - 5) + norm(coeffs[2] - cos(x)) +
          norm(coeffs[3] - 7) + norm(coeffs[4] - 1) < tol
    @test all(diffOrders .== [2, 2, 1, 3])

    # Scalar problem, multiple CHEBFUNs and scalars in operator, ver1:
    #   diff(u) + x + 3*x = tanh(x)
    myfun = (x, u) -> diff(u) + x + 3 * x
    rhs = tanh(x)
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    correctFun = (x, u) -> tanh(x) - 4 * x
    evalPt = [2.4, 2.3]
    @test norm(anonFun(1, evalPt) .- correctFun(1, evalPt)) < tol
    @test all(idx .== 1)
    @test all(domOut .== dom)
    @test norm(coeffs[1] - 1) < tol
    @test all(diffOrders .== 1)

    # Scalar problem, multiple CHEBFUNs and scalars in operator, ver2:
    #   cos(x)*(2 - sin(x) + diff(u)) + x + 3*x = tanh(x)
    myfun = (x, u) -> cos(x) .* (2 - sin(x) + diff(u)) + x + 3 * x
    rhs = tanh(x)
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    correctFun = (x, u) -> (tanh(x) - 4 * x) / cos(x) + sin(x) - 2
    evalPt = [2.4, 2.3]
    @test norm(anonFun(1, evalPt) .- correctFun(1, evalPt)) < tol
    @test all(idx .== 1)
    @test all(domOut .== dom)
    @test norm(coeffs[1] - cos(x)) < tol
    @test all(diffOrders .== 1)

    # Scalar problem, multiple CHEBFUNs and scalars in operator, ver3:
    #   2 - sin(x) + diff(u) + x + 3*x = tanh(x)
    myfun = (x, u) -> 2 - sin(x) + diff(u) + x + 3 * x
    rhs = tanh(x)
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    correctFun = (x, u) -> tanh(x) - 4 * x + sin(x) - 2
    evalPt = [2.4, 2.3]
    @test norm(anonFun(1, evalPt) .- correctFun(1, evalPt)) < tol
    @test all(idx .== 1)
    @test all(domOut .== dom)
    @test norm(coeffs[1] - 1) < tol
    @test all(diffOrders .== 1)

    # Simple coupled system, multiple CHEBFUNs and scalars in operator:
    #   4*(2 + diff(u)) + x + 3*x + 3*v = tanh(x)
    #   cos(x)*diff(v) + sin(x).*u + x + x = 2
    myfun = (x, u, v) -> [4 * (2 + diff(u)) + x + 3 * x + 3 * v;
                          cos(x) .* diff(v) + sin(x) .* u + x + x]
    rhs = [tanh(x); 2]
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    correctFun = (x, u) -> [(tanh(x) - 4 * x - 3 * u[2]) / 4 - 2;
                            (2 - 2 * x - sin(x) * u[1]) / cos(x)]
    evalPt = [2.4, 2.3]
    @test norm(anonFun(1, evalPt) - correctFun(1, evalPt)) < tol
    @test idx == [1, 2]
    @test all(domOut .== dom)
    @test norm(coeffs[1] - 4) + norm(coeffs[2] - cos(x)) < tol
    @test all(diffOrders .== [1, 1])

    # Introduce breakpoints in the RHS
    myfun = u -> cos(x) .* diff(u, 2) + 2 * abs(sin(pi * x)) .* u
    rhs = abs(x / 2 - round(x / 2)) .< 0.05
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    correctFun = (x, u) -> [u[2]; ((abs(x / 2 - ChebfunCore.mround(x / 2)) < 0.05) -
                                   2 * abs(sin(pi * x)) * u[1]) / cos(x)]
    @test norm(anonFun(0.5, [2, 1]) - correctFun(0.5, [2, 1])) < tol
    @test idx == [1]
    @test norm(domOut - ChebfunCore.munique([collect(-1.0:4.0); rhs.domain])) < tol
    @test norm(coeffs[1] - cos(x)) < tol
    @test all(diffOrders .== 2)

    # Coupled system, second order, breakpoints in the RHS as well
    myfun = (x, u, v) -> [5 * (diff(u, 2) + 3 * v);
                          cos(x) .* diff(v, 2) + abs(sin(pi * x)) .* u]
    rhs2 = abs(x / 2 - round(x / 2)) .< 0.05
    rhs = [tanh(x); rhs2]
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom)
    correctFun = (x, u) -> [u[2]; tanh(x) / 5 - 3 * u[3]; u[4];
                            ((abs(x / 2 - ChebfunCore.mround(x / 2)) < 0.05) -
                             abs(sin(pi * x)) * u[1]) / cos(x)]
    evalPt = [2, 1, 2.4, 2.3]
    @test norm(anonFun(1, evalPt) - correctFun(1, evalPt)) < tol
    @test idx == [1, 3]
    @test norm(domOut - ChebfunCore.munique([collect(-1.0:4.0); rhs.domain])) < tol
    @test norm(coeffs[1] - 5) + norm(coeffs[2] - cos(x)) < tol
    @test all(diffOrders .== 2)

    # Four variables, mixed derivatives, mixed order, CHEBMATRIX syntax
    myfun = (x, y) -> [diff(y[4], 3) + y[3] + diff(y[1]);
                       7 * diff(y[3]) + diff(y[2]);
                       5 * (diff(y[1], 2) + 3 * y[2] + coth(x + 5));
                       cos(x) .* diff(y[2], 2) + diff(y[1]) - diff(y[4], 2)]
    rhs = [exp(x); x .^ 2; tanh(x); 2]
    numVars = 4
    cellArg = 1
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(myfun, rhs, dom, numVars, cellArg)
    correctFun = (x, u) -> [u[2]; tanh(x) / 5 - 3 * u[3] - coth(x + 5);
                            u[4]; (2 - u[2] + u[8]) / cos(x);
                            (x^2 - u[4]) / 7;
                            u[7]; u[8]; exp(x) - u[5] - u[2]]
    evalPt = [2, 1, 2.4, 2.3, 1.2, 3.2, 5.1, 4.6]
    @test norm(anonFun(1, evalPt) - correctFun(1, evalPt)) < tol
    @test idx == [1, 3, 5, 6]
    @test norm(domOut - dom) < tol
    @test norm(coeffs[1] - 5) + norm(coeffs[2] - cos(x)) +
          norm(coeffs[3] - 7) + norm(coeffs[4] - 1) < tol
    @test all(diffOrders .== [2, 2, 1, 3])

    # Coupled systems -- Unsupported format, highest order derivatives in
    # the same equation
    myfun = (x, u, v) -> [diff(u, 2) + diff(v, 2); diff(u) + sin(v)]
    rhs = [1; 2]
    @test _test_toFirstOrder_errid(() -> treeVar_toFirstOrder(myfun, rhs, dom)) ==
          "CHEBFUN:TREEVAR:toFirstOrder:diffOrders"

    # Coupled systems -- Nonlinearity in highest order derivative
    myfun = (x, u, v) -> [diff(u, 2) .* diff(v); diff(v, 2) + sin(u)]
    rhs = [1; 2]
    @test _test_toFirstOrder_errid(() -> treeVar_toFirstOrder(myfun, rhs, dom)) ==
          "CHEBFUN:TREEVAR:expandTree:nonlinearity"
end

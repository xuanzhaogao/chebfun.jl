# Port of tests/chebfun/test_chebpade.m
# (Based on the Chebfun v4 test written by Ricardo Pachon, Feb. 09, 2009.)
using Chebfun, Test, LinearAlgebra
using Chebfun: polyval, warning_off, warning_on

function _hasm_cp(f, types...)
    f isa Symbol && (isdefined(Chebfun, f) || return false; f = getfield(Chebfun, f))
    hasmethod(f, Tuple{types...}) || return false
    return occursin("ChebFun", string(which(f, Tuple{types...}).sig))
end

@testset "chebfun/chebpade" begin
    # needs calculus: chebcoeffs(::ChebFun, n), norm; arith: rdivide;
    # struct: issing.
    HAS_DEPS = _hasm_cp(:chebcoeffs, ChebFun, Int) && _hasm_cp(:issing, ChebFun) &&
               _hasm_cp(:rdivide, ChebFun, ChebFun) && _hasm_cp(LinearAlgebra.norm, ChebFun, Float64) &&
               _hasm_cp(:minandmax, ChebFun)   # (norm(f, Inf) uses arith's minandmax)
    if !HAS_DEPS
        @test_broken false   # needs calculus: chebcoeffs, norm; arith: rdivide; struct: issing
    else
        # Turn off warnings.
        warning_off("all")

        # An example which doesn't require degree-reduction.
        dom = [-1, 3]

        P = chebfun([0.5045; -1.3813; 2.1122; 0.0558; -0.6817], dom, "coeffs")
        Q = chebfun([1; 0.1155; -0.8573; -0.2679; 0.5246], dom, "coeffs")
        R = P ./ Q
        p, q, r = chebpade(R, 4, 4, "maehly"; nargout = 3)
        err = norm(P - p) + norm(Q - q)
        @test err < 100 * vscale(R) * eps()

        # An example which requires degree-reduction.
        p, q, r = chebpade(P ./ Q, 6, 5, "maehly"; nargout = 3)
        err = norm(P - p) + norm(Q - q)
        @test err < 100 * vscale(R) * eps()

        # An example by Geddes.
        a = [-464 / 6375; -742 / 6375; 349 / 12750; 512 / 6375; 13 / 3400; 2129 / 51000;
             1333 / 8160; 9703 / 34000]
        b = [-32 / 85; -28 / 85; 1]
        f = chebfun(x -> polyval(a, x) / polyval(b, x))
        p, q, r = chebpade(f, 7, 2; nargout = 3)
        @test norm(f - p ./ q, Inf) < 2e-15

        cp = chebcoeffs(p, length(p))
        @test abs(cp[1] - 17 / 46) < 1e-13

        # Try non-rational and complex-valued functions.
        f = chebfun(exp)
        p, q, r = chebpade(f, 2, 3; nargout = 3)
        p2, q2, r2 = chebpade(1im * f, 2, 3; nargout = 3)
        ratio1 = p2(0.3) / p(0.3)
        ratio2 = r2(-0.4) / r(-0.4)
        @test norm([ratio1, ratio2] - [1im, 1im], Inf) < 1e-13

        # Try a call with an explicit number of coefficients in
        # the Chebyshev expansion of f.
        p, q, r = chebpade(f, 2, 2, 10; nargout = 3)
        @test norm(f - p ./ q) < 2e-4

        # Restore the warning state.
        warning_on("all")
    end
end

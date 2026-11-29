# Port of tests/misc/test_lebesgue.m
# Based on the test from Chebfun v4.
# (MATLAB [L, C] = lebesgue(...) is L, C = lebesgue(...; nargout = 2);
# max(L) / min(L) are maximum(L) / minimum(L).)
using Chebfun, Test, LinearAlgebra
using Chebfun: linspace

@testset "misc/lebesgue" begin
    pref = chebfunpref()

    tol = pref.chebfuneps

    # Test polynomial interpolation.
    # needs core: simplify(::ChebFun); arith: minandmax (norm(L, Inf))
    @test_broken begin
        L, C = lebesgue(chebpts(3); nargout = 2)
        abs(C - 5 / 4) < 10 * tol
    end

    # needs core: simplify(::ChebFun); arith: minandmax (norm(L, Inf))
    @test_broken begin
        L, C = lebesgue(legpts(3), [-1, 1]; nargout = 2)
        abs(C - 7 / 3) < 11 * tol
    end

    # needs core: simplify(::ChebFun); arith: minandmax (norm(L, Inf))
    @test_broken begin
        L, C = lebesgue(linspace(5, 9, 3), 5, 9; nargout = 2)
        abs(C - 5 / 4) < 10 * tol
    end

    # needs core: simplify(::ChebFun); arith: minandmax (norm(L, Inf))
    @test_broken begin
        L = lebesgue([1, 2], [0, 7])
        abs(norm(L, Inf) - 11) < 100 * tol
    end

    # needs core: simplify(::ChebFun); arith: minandmax (norm(L, Inf)), maximum
    @test_broken begin
        L, C = lebesgue([-1, 0, 1], [-1, 2]; nargout = 2)
        norm([7, 7] - [C, maximum(L)], Inf) < 100 * tol
    end

    # needs core: simplify(::ChebFun); arith: minimum
    @test_broken begin
        s = linspace(0.25, 1, 17)
        s = [-s; s]
        L, C = lebesgue(s; nargout = 2)
        minimum(L) > 0.999
    end

    # This test only applies to chebtechs. See #740.
    if pref.tech <: ChebTech
        # needs core: simplify(::ChebFun)
        @test_broken begin
            f = lebesgue(linspace(-1, 1, 40))
            length(f) < 1560
        end
    else
        @test true
    end

    # Test trigonometric interpolation.
    # needs arith: minandmax (norm(L, Inf))
    @test_broken begin
        L, C = lebesgue(trigpts(3), "trig"; nargout = 2)
        abs(C - 5 / 3) < 10 * tol
    end

    # needs arith: minandmax (norm(L, Inf))
    @test_broken begin
        xk = linspace(-pi, pi, 4)
        xk = xk[1:end-1]
        L, C = lebesgue(xk, [-pi, pi], "trig"; nargout = 2)
        abs(C - 5 / 3) < 10 * tol
    end

    # needs arith: minandmax (norm(L, Inf))
    @test_broken begin
        L, C = lebesgue(linspace(-pi, pi, 4), -pi, pi, "trig"; nargout = 2)
        abs(C - 5 / 3) < 10 * tol
    end

    pass11 = try
        lebesgue(trigpts(4), "trig")
        false
    catch ME
        ME isa ChebfunError &&
            ME.identifier == "CHEBFUN:lebesgue:trigLebesgue:evenLengthGrid"
    end
    @test pass11
end

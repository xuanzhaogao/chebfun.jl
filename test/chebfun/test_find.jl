# Port of tests/chebfun/test_find.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun/find" begin
    pref = chebfunpref()

    # Check the empty case:
    @test isempty(find(chebfun()))

    # Check a few simple examples:
    # needs arith: eq
    @test_broken begin
        f = chebfun(sin, [0, 2 * pi], pref)
        x = find(f .== 1 / 2) / pi
        norm(x - [1 / 6, 5 / 6], Inf) < 10 * vscale(f) * eps()
    end

    f = chebfun(exp, [-1, -0.5, 0, 0.5, 1], pref)
    # needs arith: eq
    @test_broken begin
        x = find(f .== 1)
        (length(x) == 1) && (abs(x[1]) < 10 * vscale(f) * eps())
    end
    # needs arith: le
    @test_broken begin
        x = find(f .<= 0)
        isempty(x)
    end

    f = chebfun(x -> [sin(x), exp(x)], [-pi, pi], pref)
    # needs struct: logical, extractColumns; arith: not, minus(::ChebFun, ::Number) for array-valued
    @test_broken begin
        x, col = find(.!logical(f - 0.5); nargout = 2)  # (f .== 0.5 won't work for array-valued f.)
        fx = feval(f, x)
        err = [fx[1, col[1]], fx[2, col[2]], fx[3, col[3]]]
        (length(x) == 3) && (length(col) == 3) && norm(err .- 0.5, Inf) < 10 * vscale(f) * eps()
    end

    # Check behavior for row chebfuns.
    # needs struct: logical, transpose, extractColumns; arith: not
    @test_broken begin
        x, col = find(.!logical(f - 0.5); nargout = 2)
        row, y = find(.!logical(transpose(f) - 0.5); nargout = 2)
        isequal(row, col) && isequal(x, y)
    end

    # Check error conditions.
    err = try
        find(f); nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:find:arrout"

    err = try
        f = chebfun(sin, pref)
        find(f); nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:CHEBFUN:find:infset"
end

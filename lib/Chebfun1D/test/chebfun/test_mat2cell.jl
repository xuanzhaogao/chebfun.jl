# Port of tests/chebfun/test_mat2cell.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

function _mat2cell_errid(f)
    try
        f()
    catch e
        return e isa ChebfunError ? e.identifier : string(typeof(e))
    end
    return ""
end

@testset "chebfun/mat2cell" begin
    # Obtain preferences.
    pref = chebfunpref()

    # Generate a few random points in [-1 1] to use as test values.
    seedRNG(7681)
    xr = 2 .* rand(1000) .- 1

    # Check empty case.
    C = mat2cell(chebfun())
    @test size(C) == (1, 1) && isempty(C[1])

    # Check a simple example.
    FF = (chebfun(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1], pref),
          quasimatrix(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1], pref))

    # Repeat for both array-valued CHEBFUNs and quasimatrices:
    for k in 1:2
        F = FF[k]

        f = chebfun(sin, [-1, 1], pref)
        g = chebfun(cos, [-1, 1], pref)
        h = chebfun(exp, [-1, 1], pref)
        fg = chebfun(x -> [sin(x), cos(x)], pref)

        C = mat2cell(F)
        @test size(C) == (1, 3) && (size(C[1], 2) == 1) &&
              (size(C[2], 2) == 1) && (size(C[3], 2) == 1)
        @test norm(feval(C[1], xr) - feval(f, xr), Inf) < 10 * vscale(C[1]) * eps()
        @test norm(feval(C[2], xr) - feval(g, xr), Inf) < 10 * vscale(C[2]) * eps()
        @test norm(feval(C[3], xr) - feval(h, xr), Inf) < 10 * vscale(C[3]) * eps()

        C = mat2cell(F, [2 1])
        @test size(C) == (1, 2) && (size(C[1], 2) == 2) && (size(C[2], 2) == 1)
        err = feval(C[1], xr) - feval(fg, xr)
        @test norm(vec(err), Inf) < 10 * vscale(C[1]) * eps() &&
              norm(feval(C[2], xr) - feval(h, xr), Inf) < 10 * vscale(C[2]) * eps()

        C = mat2cell(F, 1, [2 1])
        @test size(C) == (1, 2) && (size(C[1], 2) == 2) && (size(C[2], 2) == 1)
        err = feval(C[1], xr) - feval(fg, xr)
        @test norm(vec(err), Inf) < 10 * vscale(C[1]) * eps() &&
              norm(feval(C[2], xr) - feval(h, xr), Inf) < 10 * vscale(C[2]) * eps()

        # Check that sizes come out right for row chebfuns.
        Ft = transpose(F)
        ft = transpose(f)
        gt = transpose(g)
        ht = transpose(h)
        fgt = transpose(fg)

        C = mat2cell(Ft)
        @test size(C) == (3, 1) && (size(C[1], 1) == 1) &&
              (size(C[2], 1) == 1) && (size(C[3], 1) == 1)

        C = mat2cell(Ft, [2 1])
        @test size(C) == (2, 1) && (size(C[1], 1) == 2) && (size(C[2], 1) == 1)

        C = mat2cell(Ft, [2 1], 1)
        @test size(C) == (2, 1) && (size(C[1], 1) == 2) && (size(C[2], 1) == 1)

        # Check error conditions.
        @test _mat2cell_errid(() -> mat2cell(F, "bad", [2 1])) == "CHEBFUN:CHEBFUN:mat2cell:size"
        @test _mat2cell_errid(() -> mat2cell(F, 2, [2 1])) == "CHEBFUN:CHEBFUN:mat2cell:size"
        @test _mat2cell_errid(() -> mat2cell(F, 1, [2 2])) == "CHEBFUN:CHEBFUN:mat2cell:size"
        @test _mat2cell_errid(() -> mat2cell(Ft, [2 1], 2)) == "CHEBFUN:CHEBFUN:mat2cell:size"
        @test _mat2cell_errid(() -> mat2cell(Ft, [2 2], 1)) == "CHEBFUN:CHEBFUN:mat2cell:size"
    end

    ## Test for function defined on unbounded domain:

    # Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Array-valued function:
    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    opg = x -> exp.(x)
    oph = x -> [x .* exp.(x) (1 .- exp.(x)) ./ x]

    myfun = (chebfun, quasimatrix)

    for k in 1:2
        f = myfun[k](op, dom)
        F = mat2cell(f, 1, [1 2])
        F1Vals = feval(F[1], x)
        F2Vals = feval(F[2], x)

        F1Exact = opg(x)
        F2Exact = oph(x)
        err1 = F1Vals - F1Exact
        err2 = F2Vals - F2Exact

        # (MATLAB: max(eps*get(f, 'vscale')), and get(f, 'vscale') = vscale(f).)
        @test norm([err1; vec(err2)], Inf) < 1e2 * maximum(eps() * vscale(f))
    end
end

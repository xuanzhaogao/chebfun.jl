# Port of tests/chebfun/test_join.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: vscale

@testset "chebfun/join" begin
    pref = chebfunpref()
    vs(f) = maximum(vscale(f))

    # Generate a few random points in [-1 1] to use as test values.
    seedRNG(7681)
    xr = 2 .* rand(1000) .- 1

    function h_exact_fun(x)
        y = zeros(size(x))
        xl_ind = x .<= 0
        y[xl_ind] = sin.(x[xl_ind])
        xr_ind = x .> 0
        y[xr_ind] = cos.(x[xr_ind] .+ 1)
        return y
    end

    # Check scalar CHEBFUNs.
    f_op = sin
    f1 = chebfun(f_op, [-1, -0.5, 0])
    f2 = chebfun(f_op, [0, 0.5, 1])
    f = join(f1, f2)
    @test norm(feval(f, xr) - f_op.(xr), Inf) < 10 * vs(f) * eps()

    # Check array-valued CHEBFUNs.
    f_op = x -> hcat(sin.(x), cos.(x))
    f1 = chebfun(x -> [sin(x) cos(x)], [-1, -0.5, 0])
    f2 = chebfun(x -> [sin(x) cos(x)], [0, 0.5, 1])
    f = join(f1, f2)
    err = feval(f, xr) - f_op(xr)
    @test norm(vec(err), Inf) < 10 * vs(f) * eps()

    # Check for quasimatrices.  (quasimatrix and vscale of a quasimatrix are
    # ported by the struct group.)
    @testset "quasimatrix" begin
        f1q = Chebfun1D.quasimatrix(f1)
        f2q = Chebfun1D.quasimatrix(f2)
        fq = join(f1q, f2q)
        err = feval(fq, xr) - f_op(xr)
        @test norm(vec(err), Inf) < 10 * vs(fq) * eps()

        # Check row quasimatrices.
        ftq = join(transpose(f1q), transpose(f2q))
        err = feval(ftq, xr) - permutedims(f_op(xr))
        @test ftq[1, :].isTransposed && (norm(vec(err), Inf) < 10 * vs(ftq) * eps())
    end

    # Check row CHEBFUNs.
    ft = join(transpose(f1), transpose(f2))
    err = feval(ft, xr) - permutedims(f_op(xr))
    @test ft.isTransposed && (norm(vec(err), Inf) < 10 * vs(ft) * eps())

    # Check operation when the domains don't match.
    f = chebfun(sin, [-1, -0.5, 0])
    g = chebfun(cos, [1, 1.5, 2])
    h = join(f, g)
    @test isequal(h.domain, [-1, -0.5, 0, 0.5, 1]) &&
          norm(feval(h, xr) - h_exact_fun(xr), Inf) < 10 * vs(h) * eps()

    # Check error conditions.
    err = try
        join(f1, transpose(f2))
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && (err.identifier == "CHEBFUN:CHEBFUN:join:columnJoin:trans" ||
                                   err.identifier == "CHEBFUN:CHEBFUN:join:dim")

    # Test for singular function:
    op1 = x -> sin(x) / (x + 1)
    op2 = x -> sin(x)
    f = chebfun(op1, [-1, -0.5, 0], "exps", [-1, 0, 0])
    g = chebfun(op2, [1, 2])
    h = join(f, g)
    x = sort(xr)
    h_vals = feval(h, x)
    ind = x .< 0
    indComp = .!ind
    h_exact1 = op1.(x[ind])
    h_exact2 = op2.(x[indComp] .+ 1)
    h_exact = [h_exact1; h_exact2]
    err = h_exact - h_vals
    @test isequal(h.domain, [-1, -0.5, 0, 1]) && norm(err, Inf) < 1e5 * vs(h) * eps()

    # Test for function defined on unbounded domain:

    # Set the domain:
    domf = [-Inf, -3]
    domg = [1, Inf]
    domCheck = [-1e2, 1e2]

    # Generate a few random points to use as test values:
    x = Base.diff(domCheck)[1] .* rand(100) .+ domCheck[1]

    opf = x -> x * exp(x)
    f = chebfun(opf, domf)
    opg = x -> (1 - exp(-x)) / x
    g = chebfun(opg, domg)
    h = join(f, g)
    x = sort(x)
    h_vals = feval(h, x)
    ind = x .< -3
    indComp = .!ind
    h_exactf = opf.(x[ind])
    h_exactg = opg.(x[indComp] .+ (domg[1] - domf[2]))
    h_exact = [h_exactf; h_exactg]
    err = h_exact - h_vals
    @test isequal(h.domain, [-Inf, -3, Inf]) && norm(err, Inf) < 1e1 * vs(h) * eps()
end

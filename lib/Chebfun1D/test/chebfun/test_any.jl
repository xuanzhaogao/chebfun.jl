# Port of tests/chebfun/test_any.m
# (MATLAB logical row/column results are compared through vec(), so either a
# 1 x m Matrix or a Vector is accepted.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions

@testset "chebfun/any" begin
    pref = chebfunpref()

    # MATLAB try/catch checking ME.identifier.
    function throws_id(fn, id)
        try
            fn()
            return false
        catch ME
            ME isa ChebfunError || rethrow()     # (show unexpected errors)
            return ME.identifier == id
        end
    end

    # Enable breakpoint detection.
    pref.splitting = true

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1
    hvsde = x -> 0.5 * (sign(x) + 1)

    # Check empty case.
    @test !any(chebfun())                                       # pass(1)
    @test isempty(any(chebfun(), 2))                            # pass(2)

    # Check behavior for any() along continuous dimension (vector output).
    f = chebfun(x -> [sin(x), 0 * x, exp(x)], [-1, -0.5, 0, 0.5, 1], pref)
    @test vec(any(f)) == [1, 0, 1]                              # pass(2)
    @test vec(any(transpose(f), 2)) == [1, 0, 1]                # pass(3)

    pv = copy(f.pointValues)
    pv[3, 2] = NaN
    f.pointValues = pv
    @test vec(any(f, 1)) == [1, 0, 1]                           # pass(4)

    f = chebfun(x -> [0 * x, hvsde(x), exp(2 * pi * im * x)], [-1, 0, 1], pref)
    @test vec(any(f)) == [0, 1, 1]                              # pass(5)
    @test vec(any(transpose(f), 2)) == [0, 1, 1]                # pass(6)

    # Check behavior for any() along discrete dimension (chebfun output).
    f = chebfun(x -> [sin(x), 0 * x, exp(x)], pref)
    g = any(f, 2)
    @test !g.isTransposed && (length(g.funs) == 1) && all(feval(g, x) .== 1)   # pass(7)
    g = any(transpose(f), 1)
    @test g.isTransposed && (length(g.funs) == 1) && all(feval(g, x) .== 1)    # pass(8)

    f = chebfun(x -> [sin(x), 0 * x], pref)
    g = any(f, 2)
    ind = findall(vec(g.pointValues) .== 0)
    @test !g.isTransposed && !isempty(ind) &&
          all(abs.(g.domain[ind]) .< 10 * vscale(g) * eps()) &&
          vec(g.pointValues) == [1, 0, 1] && all(feval(g, x) .== 1)   # pass(9)
    g = any(transpose(f), 1)
    ind = findall(vec(g.pointValues) .== 0)
    @test g.isTransposed && !isempty(ind) &&
          all(abs.(g.domain[ind]) .< 10 * vscale(g) * eps()) &&
          vec(g.pointValues) == [1, 0, 1] && all(feval(g, x) .== 1)   # pass(10)

    f = chebfun(x -> [hvsde(x), sin(x) * hvsde(x)], [-1, 0, 1], pref)
    g = any(f, 2)
    g_exact = x -> Float64((hvsde(x) != 0) | (sin(x) * hvsde(x) != 0))
    @test !g.isTransposed && vec(g.pointValues) == [0, 1, 1] &&
          all(feval(g, x) .== g_exact.(x))                      # pass(11)

    # Check error conditions.
    @test throws_id(() -> any(f, 3), "CHEBFUN:CHEBFUN:any:dim") # pass(12)

    ## Test for singular function:

    # define the domain:
    dom = [-2.0, 7.0]

    op = x -> sin(30 * x) / ((x - dom[1]) * (x - dom[2]))
    f = chebfun(op, dom, "exps", [-1, -1], "splitting", "on")
    h1 = any(f, 1)
    h2 = any(f, 2)

    # check values:

    # Generate a few random points to use as test values:
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    @test (h1 - 1) == 0                                         # pass(13)

    fval = feval(h2, x)
    err = fval .- 1
    @test !any(err .!= 0)                                       # pass(14)

    ## Test for function defined on unbounded domain:

    # Functions on [a inf]:

    # Set the domain:
    dom = [1, Inf]

    op = x -> 1 / x^2
    f = chebfun(op, dom, "exps", [0, -2])
    @test any(f)                                                # pass(15)

    g = chebfun(x -> 0 * x, dom)
    @test !any(g)                                               # pass(16)
end

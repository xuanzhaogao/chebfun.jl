# Port of tests/chebfun/test_le.m
# (MATLAB f <= g is `f .<= g` (= le(f, g)).)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions

@testset "chebfun/le" begin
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

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1
    hvsde = x -> 0.5 * (sign(x) + 1)

    # Check the empty case.
    f = chebfun(x -> sin(x), [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun()
    @test isempty(f .<= g) && isempty(g .<= f)                  # pass(1)

    # Check a few simple examples.
    g = chebfun(x -> 0 * x + sqrt(2) / 2, pref)
    h = f .<= g
    ind = findall(abs.(h.domain .- pi / 4) .< 10 * vscale(h) * eps())
    @test !isempty(ind) && all(h.pointValues[ind] .== 1) &&
          all(feval(h, x) .- hvsde.(sqrt(2) / 2 .- sin.(x)) .== 0)   # pass(2)

    f = chebfun(x -> exp(x), pref)
    g_op = x -> (exp(0.5) - exp(-0.5)) * (x + 0.5) + exp(-0.5)
    g = chebfun(g_op, pref)
    h = f .<= g
    ind1 = findall(abs.(h.domain .- 0.5) .< 10 * vscale(h) * eps())
    ind2 = findall(abs.(h.domain .+ 0.5) .< 10 * vscale(h) * eps())

    @test !isempty(ind1) && all(h.pointValues[ind1] .== 1) &&
          !isempty(ind2) && all(h.pointValues[ind2] .== 1) &&
          all(feval(h, x) .- hvsde.(g_op.(x) .- exp.(x)) .== 0)   # pass(3)

    h = f .<= f
    @test (length(h.funs) == 1) && all(feval(h, x) .== 1)       # pass(4)

    h = f .<= -f
    @test (length(h.funs) == 1) && all(feval(h, x) .== 0)       # pass(5)

    ## Check an example where le() does not need to introduce any new breakpoints.
    f = chebfun(x -> exp(x), [-1, -0.5, 0, 0.5, 1], pref)
    h = f .<= g
    ind1 = findall(abs.(h.domain .- 0.5) .< 10 * vscale(h) * eps())
    ind2 = findall(abs.(h.domain .+ 0.5) .< 10 * vscale(h) * eps())

    @test !isempty(ind1) && all(h.pointValues[ind1] .== 1) &&
          !isempty(ind2) && all(h.pointValues[ind2] .== 1) &&
          all(feval(h, x) .- hvsde.(g_op.(x) .- exp.(x)) .== 0)   # pass(6)

    # Check error conditions.
    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1], pref)
    g = chebfun(x -> exp(2 * pi * im * x), [-1, 1], pref)

    @test throws_id(() -> f .<= g, "CHEBFUN:CHEBFUN:le:array")  # pass(7)
    @test throws_id(() -> g .<= f, "CHEBFUN:CHEBFUN:le:array")  # pass(8)

    ## Test for singular function:

    f = chebfun(x -> -sin(x) / (x + 1), "exps", [-1, 0])
    g = chebfun(x -> x * 0)
    h = (f .<= g)
    h_vals = feval(h, x)
    h_exact = hvsde.(x)
    @test (h.pointValues[1] == 0) && all(abs.(h_vals - h_exact) .== 0)   # pass(9)

    ## Test for function defined on unbounded domain:

    # Functions on [a inf]:

    # Set the domain:
    dom = [-1, Inf]
    domCheck = [-1, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    opf = x -> exp(-x) - 1
    opg = x -> x * exp(-x)
    oph = x -> Float64(opf(x) <= opg(x))

    f = chebfun(opf, dom)
    g = chebfun(opg, dom)
    h = (f .<= g)

    hVals = feval(h, x)
    hExact = oph.(x)
    err = hVals - hExact
    @test !any(err .!= 0) && vec(h.pointValues) == [0, 1, 1]   # pass(10)
end

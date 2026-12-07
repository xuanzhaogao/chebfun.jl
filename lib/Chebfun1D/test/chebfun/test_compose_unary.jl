# Port of tests/chebfun/test_compose_unary.m
# (Unary ops are scalar Julia functions; the exact values on the test points
# are op.(f_exact values).  MATLAB `[]` placeholder arguments are `nothing`.
# MATLAB isequal of numeric arrays is `==`.  MATLAB norm(A, inf) of a matrix
# is the max row sum: mnorm.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: quasimatrix
using ChebfunCore: ishappy, mnorm

@testset "chebfun/compose_unary" begin
    # Get preferences.
    pref = chebfunpref()

    # Create preference structure with splitting enabled.
    pref_split = copy(pref)
    pref_split.splitting = true

    # MATLAB's vectorised evaluation of a pointwise op at the points xs: a
    # Vector for a scalar op, an n x m Matrix for an array-valued op.
    function opvals(op, xs)
        local v = map(op, xs)
        if first(v) isa Number
            local T = mapreduce(typeof, promote_type, v)
            return T.(v)
        end
        return permutedims(reduce(hcat, [vec(collect(z)) for z in v]))
    end

    # Test composition of a function with a unary operator.
    function test_one_compose_unary(f_exact, dom, op, pref)
        # Random points to use as test values.
        Random.seed!(7681)
        local xr = 2 .* rand(100) .- 1

        local f = chebfun(f_exact, dom, pref)
        local g = compose(f, op, nothing, pref)
        local g_exact = xs -> op.(opvals(f_exact, xs))
        local xs = ((dom[end] - dom[1]) / 2) .* xr .+ dom[1] .+ (dom[end] - dom[1]) / 2
        local err = mnorm(feval(g, xs) - g_exact(xs), Inf)
        return (err < 1e2 * vscale(g) * eps()) &&
               (g_exact(domain(f)) == feval(g, domain(f)))
    end

    # Test composition of a function with a unary operator.
    function test_one_compose_unary_quasi(f_exact, dom, op, pref)
        # Random points to use as test values.
        Random.seed!(7681)
        local xr = 2 .* rand(100) .- 1

        local f = quasimatrix(f_exact, dom, pref)
        local g = compose(f, op, nothing, pref)
        local g_exact = xs -> op.(opvals(f_exact, xs))
        local xs = ((dom[end] - dom[1]) / 2) .* xr .+ dom[1] .+ (dom[end] - dom[1]) / 2
        local err = mnorm(feval(g, xs) - g_exact(xs), Inf)
        return (err < 20 * vscale(g) * eps()) &&
               (g_exact(domain(f)) == feval(g, domain(f)))
    end

    # Test empty input.
    f = chebfun()
    g = compose(f, sin, nothing, pref)
    @test isempty(g)                                            # pass(1)

    # Smooth operator with smooth function.
    @test test_one_compose_unary(x -> cos(x - 0.1), [-1, 1], exp, pref)   # pass(2)

    # Smooth operator with smooth function, non-default domain.
    @test test_one_compose_unary(x -> 1 / (1 + (x - 0.1)^2), [-5, 5],
                                 x -> sin(20 * x), pref)        # pass(3)

    # Smooth operator with non-smooth function.
    @test test_one_compose_unary(x -> abs(x + 0.2) + abs(x - 0.3),
                                 [-1, -0.2, 0.3, 1], x -> cos(x^2), pref)   # pass(4)

    # Non-smooth operator with smooth function, splitting disabled.
    # (MATLAB turns all warnings off first; Julia's lastwarn() only records
    # enabled warnings, so the warning is left on here.)
    lastwarn("")
    test_one_compose_unary(x -> sin(10 * (x - 0.1)), [-1, 1], abs, pref)
    warnmsg, warnid = lastwarn()
    @test warnid == "CHEBFUN:CHEBFUN:compose:resolve"           # pass(5)

    # Non-smooth operator with smooth function, splitting enabled.
    @test test_one_compose_unary(x -> sin(10 * (x - 0.1)), [-1, 1], abs,
                                 pref_split)                    # pass(6)

    # Non-smooth operator with non-smooth function.
    @test test_one_compose_unary(x -> abs(sin(3 * (x - 0.1))) - 0.5,
                                 [-1, -0.95, 0.1, 1], abs, pref_split)   # pass(7)

    # Test array-valued chebfun.
    @test test_one_compose_unary(x -> [cos(2 * (x + 0.2)), sin(2 * (x - 0.1))],
                                 [-1, 1], exp, pref)            # pass(8)

    # Test quasimatrix.
    @test test_one_compose_unary_quasi(x -> [cos(2 * (x + 0.2)), sin(2 * (x - 0.1))],
                                       [-1, 1], exp, pref)      # pass(9)

    ## Test for singular function:
    dom = [0.0, 1.0]

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = (dom[2] - dom[1]) .* rand(100) .+ dom[1]

    f = chebfun(x -> sqrt(x), dom, "blowup", 2)
    g = sin(f)
    gVals = feval(g, x)
    opg = x -> sin(sqrt(x))
    gExact = opg.(x)
    err = gVals - gExact
    @test (norm(err, Inf) < 1e1 * vscale(g) * eps()) &&
          (opg.(domain(f)) == feval(g, domain(f)))              # pass(10)

    ## Compose a function defined on an unbounded domain with an operator, i.e.
    # OP(F)

    # Set the domain:
    dom = [0, Inf]
    domCheck = [0, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    opf = x -> exp(-x)
    opg = x -> sin(exp(-x))
    f = chebfun(opf, dom)
    g = compose(f, sin)
    gVals = feval(g, x)
    gExact = opg.(x)
    err = gVals - gExact
    @test norm(err, Inf) < 1e1 * eps() * get(g, "vscale")      # pass(11)

    ## Test related to #686

    vals = [3.141592652798157
            3.141592652796547
            3.141592652772516
            3.141592652667793
            3.141592652373061
            3.141592651675060
            3.141592650102323
            3.141592646526151
            3.141592638146115
            3.141592617916730
            3.141592568136906
            3.141592445124339
            3.141592145023115
            3.141591435222665
            3.141589837802166
            3.141586481864910
            3.141580027749437
            3.141568894324190
            3.141552052732393
            3.141530333262496
            3.141507475435311
            3.141489646225016
            3.141482861866948]
    u = chebfun(vals, "tech", ChebTech2)
    v = sin(u)
    @test ishappy(v) && length(v) < 1e3                         # pass(12)

    f = chebfun(ComplexF64, x -> complex(0.75 + x / 16, 0.0), [-1, 1])
    twice(x::Float64) = 2x
    h = compose(f, twice)
    @test h([-1.0, 0.25, 1.0]) ≈ [1.375, 1.53125, 1.625] atol=10eps() rtol=0
end

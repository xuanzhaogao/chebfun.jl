# Port of tests/chebfun/test_mtimes.m
# (MATLAB's vectorised handles f_op(x) are scalar Julia functions; the exact
# values on the test points are built with `opvals`.  MATLAB size() of a
# scalar is [1 1]: `msize`.  Column * row CHEBFUN products are CHEBFUN2
# objects: those checks run only once the chebfun2 component exists.)
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random, SpecialFunctions
using Chebfun1D: quasimatrix, cheb2quasi
using ChebfunCore: mnorm, mtimes

@testset "chebfun/mtimes" begin
    pref = chebfunpref()
    has_chebfun2 = isdefined(ChebfunMultivariate, :chebfun2)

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
    vecop(op) = xs -> opvals(op, xs)                    # @(x) f_op(x)

    # Test the multiplication of a chebfun F, specified by F_EXACT, by a scalar
    # ALPHA using a grid of points X in [-1  1] for testing samples.
    function test_mult_function_by_scalar(f, f_exact, alpha, xs)
        local g1 = f * alpha
        local g2 = alpha * f
        local r1 = isequal(g1, g2)
        local err = feval(g1, xs) - f_exact(xs) * alpha
        local r2 = norm(vec(err), Inf) < 1e2 * maximum(vscale(g1) * eps())
        return (r1, r2)
    end

    function causesDimensionError(op)
        try
            op()
            return false
        catch ME
            return ME isa ChebfunError && ME.identifier == "CHEBFUN:CHEBFUN:mtimes:dims"
        end
    end

    msize(a) = a isa Number ? (1, 1) : size(a)

    # Generate a few random points to use as test values.
    Random.seed!(6178)
    x = 2 .* rand(100) .- 1

    # Random numbers to use as arbitrary multiplicative constants.
    alpha = -0.194758928283640 + 0.075474485412665im

    ## SCALAR-VALUED

    # Check operation for empty inputs.
    f = chebfun(sin, [-1, 1], pref)
    @test isempty(f * zeros(0, 0))      # pass(1)  (MATLAB: f*[])
    @test isempty(f * chebfun())        # pass(2)

    # Turn on splitting, since we'll need it for the rest of the tests.
    pref.splitting = true

    # Test multiplication by scalars.
    f1_op = x -> sin(x) * abs(x - 0.1)
    f1 = chebfun(f1_op, pref)
    r = test_mult_function_by_scalar(f1, vecop(f1_op), alpha, x)
    @test r[1]                          # pass(3)
    @test r[2]                          # pass(4)

    # Test use of mtimes() to compute products.
    f = chebfun([x -> sin(2 * pi * x), x -> cos(2 * pi * x)], [-1, 0, 1])
    g = chebfun([x -> exp(2 * pi * im * x), x -> cos(2 * pi * x)], [-1, 0, 1])
    tol = 10 * max(vscale(f) * eps(), vscale(g) * eps())
    @test abs(transpose(g) * f - (0.5 + 0.5im)) < tol            # pass(5)

    ## ARRAY-VALUED

    # Test operation for array-valued chebfuns.
    f2_op = x -> [sin(x) * abs(x - 0.1), exp(x)]
    f2 = chebfun(f2_op, pref)
    r = test_mult_function_by_scalar(f2, vecop(f2_op), alpha, x)
    @test r[1]                          # pass(6)
    @test r[2]                          # pass(7)

    f = chebfun([x -> [sin(2 * pi * x), sin(2 * pi * x)],
                 x -> [cos(2 * pi * x), cos(4 * pi * x)]], [-1, 0, 1])
    g = chebfun([x -> [sin(4 * pi * x), sin(4 * pi * x)],
                 x -> [cos(2 * pi * x), cos(4 * pi * x)]], [-1, 0, 1])
    err = transpose(g) * f - [0.5 0; 0 0.5]
    tol = 10 * max(vscale(f) * eps(), vscale(g) * eps())
    @test norm(vec(err), Inf) < tol                             # pass(8)

    A = randn(2, 2)
    g = f2 * A
    g_exact = xs -> opvals(x -> [sin(x) * abs(x - 0.1), exp(x)], xs) * A
    err = abs.(feval(g, x) - g_exact(x))
    @test maximum(vec(err)) < 10 * vscale(g) * eps()            # pass(9)

    h = A * transpose(f2)
    h_exact = xs -> A * transpose(opvals(x -> [sin(x) * abs(x - 0.1), exp(x)], xs))
    err = abs.(feval(h, x) - h_exact(x))
    @test maximum(vec(err)) < 10 * vscale(h) * eps()            # pass(10)

    ## QUASIMATRIX

    # Test operation for array-valued chebfuns.
    f2_op = x -> [sin(x) * abs(x - 0.1), exp(x)]
    f2q = quasimatrix(f2_op, pref)
    r = test_mult_function_by_scalar(f2q, vecop(f2_op), alpha, x)
    @test r[1]                          # pass(11)
    @test r[2]                          # pass(12)

    f = chebfun([x -> [sin(2 * pi * x), sin(2 * pi * x)],
                 x -> [cos(2 * pi * x), cos(4 * pi * x)]], [-1, 0, 1])
    g = chebfun([x -> [sin(4 * pi * x), sin(4 * pi * x)],
                 x -> [cos(2 * pi * x), cos(4 * pi * x)]], [-1, 0, 1])
    fq = quasimatrix(f)
    gq = quasimatrix(g)

    err = transpose(gq) * f - [0.5 0; 0 0.5]
    tol = 10 * max(vscale(f) * eps(), vscale(g) * eps())
    @test norm(vec(err), Inf) < tol                             # pass(13)
    err = transpose(g) * fq - [0.5 0; 0 0.5]
    tol = 10 * max(vscale(f) * eps(), vscale(g) * eps())
    @test norm(vec(err), Inf) < tol                             # pass(14)
    err = transpose(gq) * fq - [0.5 0; 0 0.5]
    tol = 10 * max(vscale(f) * eps(), vscale(g) * eps())
    @test norm(vec(err), Inf) < tol                             # pass(15)

    A = randn(2, 2)
    g = f2q * A
    g_exact = xs -> opvals(f2_op, xs) * A
    err = abs.(feval(g, x) - g_exact(x))
    @test maximum(vec(err)) < 10 * vscale(g) * eps()            # pass(16)

    h = A * transpose(f2q)
    h_exact = xs -> A * transpose(opvals(x -> [sin(x) * abs(x - 0.1), exp(x)], xs))
    err = abs.(feval(h, x) - h_exact(x))
    @test maximum(vec(err)) < 10 * vscale(h) * eps()            # pass(17)

    ## Test error conditions.
    # MATLAB: f*'X' throws CHEBFUN:CHEBFUN:mtimes:unknown (char input).
    # API?: a String operand is only required to throw (any exception) here.
    @test_throws Exception mtimes(f, "X")                       # pass(18)

    @test try
        f * f1
        true
    catch ME
        ME isa ChebfunError || rethrow()     # (show unexpected errors)
        ME.identifier == "CHEBFUN:CHEBFUN:dimCheck:dim"
    end
    # (pass(19): the @test try ... end above)

    @test (f * g; true)                                         # pass(20)

    ## Test on SINGFUN - multiplication by scalar:

    f = chebfun(x -> sin(20 * x) / ((x + 1)^0.5), "exps", [-0.5, 0], "splitting", "on")
    h = 3 * f
    h_op = x -> 3 * sin(20 * x) / ((x + 1)^0.5)
    h_vals = feval(h, x)
    h_exact = h_op.(x)
    err = h_vals - h_exact
    @test norm(err, Inf) < 1e4 * vscale(h) * eps()              # pass(21)

    ## Test on SINGFUN - multiplication of a column CHEBFUN and a row CHEBFUN:

    f = chebfun(x -> sin(20 * x) / ((x + 1)^0.5), "exps", [-0.5, 0], "splitting", "on")
    f = transpose(f)
    g = chebfun(x -> cos(30 * x), "splitting", "on")
    h = f * g
    h_exact = 0.13033807496531659
    err = h - h_exact
    @test abs(err) < 1e2 * h_exact * eps()                      # pass(22)

    ## Tests for function defined on unbounded domain:

    # Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    domCheck = [-1e6, -3 * pi]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    # Array-valued function:
    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    f = chebfun(op, dom)
    A = randn(3, 3)
    g = f * A
    gVals = feval(g, x)

    gExact = opvals(op, x) * A
    err = gVals - gExact
    @test mnorm(err, Inf) < 1e2 * maximum(eps() * get(g, "vscale"))   # pass(23)

    # Some tests which make sure MTIMES behaves correctly regarding the
    # dimensions of its inputs.
    f = chebfun(sin)
    A = chebfun(x -> [sin(x), cos(x), exp(x)])
    Q = cheb2quasi(A)

    @test msize(f' * f) == (1, 1)                               # pass(24)
    if has_chebfun2
        @test size(f * f') == (Inf, Inf)                        # pass(25)
    end
    @test size(f * [1 2]) == (Inf, 2)                           # pass(26)
    @test size(reshape([1, 2], 2, 1) * f') == (2, Inf)          # pass(27)
    @test msize(A' * A) == (3, 3)                               # pass(28)
    if has_chebfun2
        @test size(A * A') == (Inf, Inf)                        # pass(29)
    end
    @test msize(f' * A) == (1, 3)                               # pass(30)
    @test msize(A' * f) == (3, 1)                               # pass(31)
    @test size(A * ones(3, 2)) == (Inf, 2)                      # pass(32)
    @test size(A * ones(3, 3)) == (Inf, 3)                      # pass(33)
    @test size(A * ones(3, 4)) == (Inf, 4)                      # pass(34)
    @test size(ones(2, 3) * A') == (2, Inf)                     # pass(35)
    @test size(ones(3, 3) * A') == (3, Inf)                     # pass(36)
    @test size(ones(4, 3) * A') == (4, Inf)                     # pass(37)
    @test msize(Q' * Q) == (3, 3)                               # pass(38)
    if has_chebfun2
        @test size(Q * Q') == (Inf, Inf)                        # pass(39)
    end
    @test msize(f' * Q) == (1, 3)                               # pass(40)
    @test msize(Q' * f) == (3, 1)                               # pass(41)
    @test size(Q * ones(3, 2)) == (Inf, 2)                      # pass(42)
    @test size(Q * ones(3, 3)) == (Inf, 3)                      # pass(43)
    @test size(Q * ones(3, 4)) == (Inf, 4)                      # pass(44)
    @test size(ones(2, 3) * Q') == (2, Inf)                     # pass(45)
    @test size(ones(3, 3) * Q') == (3, Inf)                     # pass(46)
    @test size(ones(4, 3) * Q') == (4, Inf)                     # pass(47)
    @test causesDimensionError(() -> ones(3, 2) * A)            # pass(48)
    @test causesDimensionError(() -> ones(3, 3) * A)            # pass(49)
    @test causesDimensionError(() -> ones(3, 4) * A)            # pass(50)
    @test causesDimensionError(() -> A' * ones(2, 3))           # pass(51)
    @test causesDimensionError(() -> A' * ones(3, 3))           # pass(52)
    @test causesDimensionError(() -> A' * ones(4, 3))           # pass(53)
    @test causesDimensionError(() -> ones(3, 2) * Q)            # pass(54)
    @test causesDimensionError(() -> ones(3, 3) * Q)            # pass(55)
    @test causesDimensionError(() -> ones(3, 4) * Q)            # pass(56)
    @test causesDimensionError(() -> Q' * ones(2, 3))           # pass(57)
    @test causesDimensionError(() -> Q' * ones(3, 3))           # pass(58)
    @test causesDimensionError(() -> Q' * ones(4, 3))           # pass(59)
    @test !causesDimensionError(() -> A * A)    # pass(60)  These are now supported!
    @test !causesDimensionError(() -> A' * A')  # pass(61)
    @test !causesDimensionError(() -> Q * Q)    # pass(62)
    @test !causesDimensionError(() -> Q' * Q')  # pass(63)

    ## Chebfun2 outerproducts
    # These are the same as in test_kron, just want to ensure that the syntax
    # works!  (Run only once the chebfun2 component exists.)
    if has_chebfun2
        # Rank 1 chebfun2
        tol = 20 * pref.cheb2Prefs.chebfun2eps

        f = chebfun(x -> x^2, pref)
        g = chebfun(y -> sin(y), pref)

        h1 = ChebfunMultivariate.chebfun2((x, y) -> x^2 * sin(y))
        h2 = ChebfunMultivariate.chebfun2((x, y) -> y^2 * sin(x))

        @test norm(h1 - kron(f', g)) < tol                      # pass(64)
        @test norm(h2 - kron(f, g')) < tol                      # pass(65)
        @test norm(h1 - g * f') < tol                           # pass(66)
        @test norm(h2 - f * g') < tol                           # pass(67)

        # Different domain in x and y
        d = [-2, pi, -pi, 2]
        f = chebfun(x -> x^2, d[1:2], pref)
        g = chebfun(y -> sin(y), d[3:4], pref)

        h1 = ChebfunMultivariate.chebfun2((x, y) -> x^2 * sin(y), d)
        h2 = ChebfunMultivariate.chebfun2((x, y) -> y^2 * sin(x), [d[3:4]; d[1:2]])

        @test norm(h1 - kron(f', g)) < 10 * tol                 # pass(68)
        @test norm(h2 - kron(f, g')) < 10 * tol                 # pass(69)
        @test norm(h1 - g * f') < 10 * tol                      # pass(70)
        @test norm(h2 - f * g') < 10 * tol                      # pass(71)

        # Quasimatrices and rank 4 chebfun2
        x = chebfun(x -> x, [-1, 1], pref)
        F = [1 x x .^ 2 x .^ 4]
        G = [1 cos(x) sin(x) x .^ 5]

        h1 = ChebfunMultivariate.chebfun2((x, y) -> 1 + x * cos(y) + x^2 * sin(y) + x^4 * y^5)
        h2 = ChebfunMultivariate.chebfun2((x, y) -> 1 + y * cos(x) + y^2 * sin(x) + y^4 * x^5)

        @test norm(h1 - kron(F', G)) < tol                      # pass(72)
        @test norm(h2 - kron(F, G')) < tol                      # pass(73)
        @test norm(h1 - G * F') < tol                           # pass(74)
        @test norm(h2 - F * G') < tol                           # pass(75)

        # Different domains and quasimatrices
        x = chebfun(x -> x, [-2, 1], pref)
        y = chebfun(x -> x, [-1, 1], pref)
        d = [-2, 1, -1, 1]
        F = [1 x x .^ 2 x .^ 4]
        G = [1 cos(y) sin(y) y .^ 5]
        h1 = ChebfunMultivariate.chebfun2((x, y) -> 1 + x * cos(y) + x^2 * sin(y) + x^4 * y^5, d)
        h2 = ChebfunMultivariate.chebfun2((x, y) -> 1 + y * cos(x) + y^2 * sin(x) + y^4 * x^5, [d[3:4]; d[1:2]])

        @test norm(h1 - kron(F', G)) < 1e1 * tol                # pass(76)
        @test norm(h2 - kron(F, G')) < 1e1 * tol                # pass(77)
        @test norm(h1 - G * F') < 1e1 * tol                     # pass(78)
        @test norm(h2 - F * G') < 1e1 * tol                     # pass(79)

        # Row quasimatrices and chebfun2
        x = chebfun(x -> x, [-1, 1], pref)
        F = [1 x x .^ 2 x .^ 4]
        h1 = ChebfunMultivariate.chebfun2((x, y) -> 1 + x * cos(y) + x^2 * sin(y) + x^4 * y^5)

        @test norm(F' * h1 - (h1' * F)') < tol                  # pass(80)
    end
end

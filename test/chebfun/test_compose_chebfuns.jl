# Port of tests/chebfun/test_compose_chebfuns.m
# (Exact values g_exact(f_exact(x)) are built from the scalar Julia ops with
# `opvals`.  MATLAB `[]` placeholder arguments are `nothing`.  MATLAB isequal
# of numeric arrays is `==`.  MATLAB norm(A, inf) of a matrix is the max row
# sum: mnorm.  The CHEBFUN2/CHEBFUN2V/CHEBFUN3/CHEBFUN3V checks run only once
# those components exist.)
using Chebfun, Test, LinearAlgebra, Random, SpecialFunctions
import FFTW, Libdl
using Chebfun: quasimatrix, extractColumns, isPeriodicTech, mnorm

@testset "chebfun/compose_chebfuns" begin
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

    # MATLAB g_exact(f_exact(x)) with vectorised handles.
    function composevals(g_exact, f_exact, xs)
        local fv = opvals(f_exact, xs)
        return fv isa AbstractVector ? opvals(g_exact, fv) : g_exact.(fv)
    end

    # Test composition of two chebfuns.
    function test_one_compose_chebfuns(f_exact, g_exact, dom, pref)
        # Random points to use as test values.
        Random.seed!(7681)
        local xr = 2 .* rand(100) .- 1

        local f = chebfun(f_exact, dom, pref)
        local g = chebfun(g_exact, dom, pref)
        local h = compose(f, g, nothing, pref)
        local xs = ((dom[end] - dom[1]) / 2) .* xr .+ dom[1] .+ (dom[end] - dom[1]) / 2
        local err = mnorm(feval(h, xs) - composevals(g_exact, f_exact, xs), Inf)
        local fdom = float.(dom)
        return (err < 20 * vscale(h) * eps()) &&
               (feval(g, feval(f, fdom)) == feval(h, fdom))
    end

    # Test composition of two chebfuns or quasimatrices.
    function test_one_compose_chebfuns_quasi(f_exact, g_exact, dom, pref, f, g)
        # Random points to use as test values.
        Random.seed!(7681)
        local xr = 2 .* rand(100) .- 1
        local h = compose(f, g, nothing, pref)
        local xs = ((dom[end] - dom[1]) / 2) .* xr .+ dom[1] .+ (dom[end] - dom[1]) / 2
        local err = mnorm(feval(h, xs) - composevals(g_exact, f_exact, xs), Inf)
        local fdom = float.(dom)
        return (err < 20 * vscale(h) * eps()) &&
               (feval(g, feval(f, fdom)) == feval(h, fdom))
    end

    # [TODO]:  Once composeChebfuns() can handle domain checks, test that too.

    # Two smooth chebfuns.
    @test test_one_compose_chebfuns(x -> cos(2 * (x + 0.2)), x -> sin(x - 0.1),
                                    [-1, 1], pref)              # pass(1)

    # Two smooth chebfuns, non-default domain.
    @test test_one_compose_chebfuns(x -> cos(2 * (x + 0.2)), x -> sin(x - 0.1),
                                    [-2, 7], pref)              # pass(2)

    # Smooth chebfun of a non-smooth chebfun.
    @test test_one_compose_chebfuns(x -> abs(cos(2 * (x + 0.2))), x -> sin(x - 0.1),
                                    [-1, 1], pref_split)        # pass(3)

    # Non-smooth chebfun of a smooth chebfun.
    @test test_one_compose_chebfuns(x -> sin(x - 0.1), x -> abs(cos(2 * (x + 0.2))),
                                    [-1, 1], pref_split)        # pass(4)

    # Non-smooth chebfun of a non-smooth chebfun.
    @test test_one_compose_chebfuns(x -> abs(sin(2 * (x - 0.1))),
                                    x -> abs(cos(2 * (x + 0.2))), [-1, 1], pref_split)   # pass(5)

    # Single-column chebfun of an array-valued chebfun.
    @test test_one_compose_chebfuns(x -> [sin(x - 0.1), cos(x - 0.2)], x -> exp(x),
                                    [-1, 1], pref)              # pass(6)

    # Array-valued chebfun of a single-column chebfun.
    @test test_one_compose_chebfuns(x -> exp(x) / exp(1), x -> [sin(x - 0.1), cos(x - 0.2)],
                                    [-1, 1], pref)              # pass(7)

    # Single-column chebfun of an array-valued chebfun.
    f_exact = x -> [sin(x - 0.1), cos(x - 0.2)]
    g_exact = x -> exp(x)
    fq = quasimatrix(f_exact, [-1, 1], pref)
    g = chebfun(g_exact, [-1, 1], pref)
    @test test_one_compose_chebfuns_quasi(f_exact, g_exact, [-1, 1], pref, fq, g)   # pass(8)

    # Array-valued chebfun of a single-column chebfun.
    f_exact = x -> exp(x) / exp(1)
    g_exact = x -> [sin(x - 0.1), cos(x - 0.2)]
    f = chebfun(f_exact, [-1, 1], pref)
    gq = quasimatrix(g_exact, [-1, 1], pref)
    @test test_one_compose_chebfuns_quasi(f_exact, g_exact, [-1, 1], pref, f, gq)   # pass(9)

    # Can't compose two array-valued chebfuns.
    @test_throws Exception test_one_compose_chebfuns(x -> [sin(x), cos(x)],
                                                     x -> [exp(x), -sin(x)], [-1, 1], pref)   # pass(10)

    ## Compose a function defined on unbounded domain with a function defined on
    # bounded domain, i.e. G(F):

    # Set the domain:
    dom = [0, Inf]
    domCheck = [0, 1e2]

    # Generate a few random points to use as test values:
    x = (domCheck[2] - domCheck[1]) .* rand(100) .+ domCheck[1]

    opf = x -> exp(-x)
    opg = x -> cos(x)
    oph = x -> cos(exp(-x))
    f = chebfun(opf, dom)
    g = chebfun(opg, [-1, 1])
    h = compose(f, g)
    hVals = feval(h, x)
    hExact = oph.(x)
    err = hVals - hExact
    @test norm(err, Inf) < 1e1 * eps() * get(h, "vscale")      # pass(11)

    ## Test compose with a discontinuous breakpoint. See #1074.
    ep = 0.25
    x = chebfun(x -> x)     # (MATLAB: chebfun('x'))
    F = (abs(x) .< ep) / (2 * ep)
    @test get(F(x), "ishappy")                                  # pass(12)

    ## Test composition g(f) of a periodic chebfun f and a chebfun g.  See #1963.
    f = chebfun(x -> sin(pi * x), "trig")
    x = chebfun(x -> x)     # (MATLAB: cheb.x)
    g = x .^ 2
    h = g(f)
    @test isPeriodicTech(h)                                     # pass(13)

    G = [exp(x) abs(x)]
    H = G(f)
    @test isPeriodicTech(extractColumns(H, 1))                  # pass(14)
    @test !isPeriodicTech(extractColumns(H, 2))                 # pass(15)

    ## Test composition with a CHEBFUN2:
    if isdefined(Chebfun, :chebfun2)
        Fr = chebfun(t -> [cos(t), sin(t)], [-pi, pi])  # Two real columns.
        Fc = chebfun(t -> exp(im * t), [-pi, pi])       # One complex column.
        g = Chebfun.chebfun2((x, y) -> x^2 + y^2)
        h_true = chebfun(t -> 1 + 0 * t, [-pi, pi])
        hr = compose(Fr, g)
        hc = compose(Fc, g)
        @test norm(hr - h_true) < 100 * eps()                   # pass(16)
        @test norm(hc - h_true) < 100 * eps()                   # pass(17)

        ## Test composition of a periodic CHEBFUN with a CHEBFUN2:
        F = chebfun(t -> [cos(t), sin(t)], [-pi, pi], "trig")
        g = Chebfun.chebfun2((x, y) -> x + y)
        h_true = chebfun(t -> cos(t) + sin(t), [-pi, pi], "trig")
        h = compose(F, g)
        @test norm(h - h_true) < 100 * eps()                    # pass(18)
        @test isPeriodicTech(h)                                 # pass(19)

        ## Test composition [periodic, nonperiodic] with a CHEBFUN2:
        F = [chebfun(t -> cos(t), [-pi, pi], "trig") chebfun(t -> sin(t), [-pi, pi])]
        g = Chebfun.chebfun2((x, y) -> x + y)
        h = compose(F, g)
        @test !isPeriodicTech(h)                                # pass(20)
    end

    ## Test composition with a CHEBFUN2V:
    if isdefined(Chebfun, :chebfun2v)
        Fr = chebfun(t -> [cos(t), sin(t)], [-pi, pi])  # Two real columns.
        Fc = chebfun(t -> exp(im * t), [-pi, pi])       # One complex column.
        G = Chebfun.chebfun2v((x, y) -> x^2 + y^2, (x, y) -> x)
        H_true = chebfun(t -> [1 + 0 * t, cos(t)], [-pi, pi])
        Hr = compose(Fr, G)
        Hc = compose(Fc, G)
        @test norm(Hr - H_true) < 100 * eps()                   # pass(21)
        @test norm(Hc - H_true) < 100 * eps()                   # pass(22)

        ## Test composition of a periodic CHEBFUN with a CHEBFUN2V
        F = chebfun(t -> [cos(t), sin(t)], [-pi, pi], "trig")
        g = Chebfun.chebfun2v((x, y) -> x, (x, y) -> y)
        h_true = chebfun(t -> [cos(t), sin(t)], [-pi, pi], "trig")
        h = compose(F, g)
        @test norm(h - h_true) < 100 * eps()                    # pass(23)
        @test isPeriodicTech(h)                                 # pass(24)
    end

    ## Test composition with a CHEBFUN3:
    if isdefined(Chebfun, :chebfun3)
        F = chebfun(t -> [cos(t), sin(t), t], [-pi, pi])
        g = Chebfun.chebfun3((x, y, z) -> x^2 + y^2 + z^2)
        h_true = chebfun(t -> 1 + t^2, [-pi, pi])
        h = compose(F, g)
        @test norm(h - h_true) < 100 * eps()                    # pass(25)

        F = chebfun(t -> [cos(t), sin(t), im * t], [-pi, pi])
        g = Chebfun.chebfun3((x, y, z) -> x^2 + y^2 + z^2)
        @test try
            compose(F, g)
            false
        catch EM
            EM isa ChebfunError || rethrow()     # (show unexpected errors)
            EM.identifier == "CHEBFUN:CHEBFUN:compose:complex3"
        end
        # (pass(26): the @test try ... end above)
    end

    ## Test composition with a CHEBFUN3V:
    if isdefined(Chebfun, :chebfun3v)
        F = chebfun(t -> [cos(t), sin(t), t], [-pi, pi])
        G = Chebfun.chebfun3v((x, y, z) -> x^2 + y^2, (x, y, z) -> z)
        H_true = chebfun(t -> [1 + 0 * t, t], [-pi, pi])
        H = compose(F, G)
        @test norm(H - H_true) < 100 * eps()                    # pass(27)
    end

    ## Test composition of a periodic CHEBFUN with a CHEBFUN3 and CHEBFUN3V:
    if isdefined(Chebfun, :chebfun3) && isdefined(Chebfun, :chebfun3v)
        F = chebfun(t -> [cos(t), sin(t), cos(2 * t)], [-pi, pi], "trig")
        g = Chebfun.chebfun3((x, y, z) -> x^2 + y^2 + z^2)
        h_true = chebfun(t -> 1 + cos(2 * t)^2, [-pi, pi], "trig")
        h = compose(F, g)
        # OpenBLAS/MKL thin QR rounding changes the DEIM pivots of g.
        # Replaying MATLAB's MKL QR on the same fibers passes (docs/src/dev/porting_notes.md).
        @test_broken norm(h - h_true) < 10 * eps()              # pass(28)
        @test isPeriodicTech(h)                                 # pass(29)

        G = Chebfun.chebfun3v((x, y, z) -> x^2 + y^2, (x, y, z) -> z)
        H = G(F)
        @test isPeriodicTech(H)                                 # pass(30)
    end

    if isdefined(Chebfun, :chebfun3)
        function test_mixed_samples()
            values = [complex(sin(i * j / 7) + cos(i * (j + 2) / 13),
                              j <= 2 ? 0.0 : cos(i * j / 9)) for i in 1:17, j in 1:5]
            F = chebfun(values)
            X, Y = extractColumns(F, 1), extractColumns(F, 2)
            @test isreal(X)
            @test isreal(Y)
            @test !isreal(extractColumns(F, 3))

            g = Chebfun.chebfun3((x, y, z) -> x^2 + y^2 + z^2, [-2, 2, -2, 2, -2, 2])
            h = compose([X Y X], g)
            t = 0.2
            @test abs(h(t) - (2 * X(t)^2 + Y(t)^2)) < 10 * eps()
        end

        @testset "real columns extracted from mixed samples" begin
            test_mixed_samples()
            previous = Chebfun.fftw_library()
            bundled = Libdl.dlpath(Libdl.dlopen(FFTW.libfftw3))
            if bundled != previous
                Chebfun.use_fftw_library(bundled)
                try
                    @testset "bundled FFTW selected by path" begin
                        test_mixed_samples()
                    end
                finally
                    Chebfun.use_fftw_library(previous)
                end
            end
        end
    end
end

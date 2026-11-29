# Port of tests/chebfun3/test_plotting.m
# (Graphics are not ported: the data functions plotData, sliceData,
# isosurfaceData, scanData and surfData of the MATLAB plotting methods are
# checked not to crash.)
using Chebfun, Test, LinearAlgebra

@testset "chebfun3/plotting" begin
    doesNotCrash(fn) = try
        fn()
        true
    catch
        false
    end

    f1 = chebfun3((x, y, z) -> x * y * z, [-1, 2, -1, 2, -1, 2])
    f2 = chebfun3((x, y, z) -> exp(cos(1im * x * y * z)))

    for f in (f1, f2)
        @test doesNotCrash(() -> plotData(f))
        @test doesNotCrash(() -> sliceData(f, "noslider"))
        @test doesNotCrash(() -> sliceData(f, 0.5, -0.3, 0.9))
        @test doesNotCrash(() -> isosurfaceData(f, "noslider"))
        @test doesNotCrash(() -> isosurfaceData(f, [0.5, -0.6]))
        @test doesNotCrash(() -> scanData(f))
        @test doesNotCrash(() -> scanData(f, 1))
        @test doesNotCrash(() -> scanData(f, 1, "hold"))
        @test doesNotCrash(() -> scanData(f, 3))
        @test doesNotCrash(() -> scanData(f, "hold"))
        @test doesNotCrash(() -> scanData(f, 2, "hold"))
        @test doesNotCrash(() -> isosurfaceData(f))
        @test doesNotCrash(() -> sliceData(f))
    end
    @test doesNotCrash(() -> surfData(f1))
    # (f2 is exp(cos(i x y z)) = exp(cosh(x y z)): real-valued in exact
    # arithmetic, as in MATLAB its values are real.)
    @test doesNotCrash(() -> surfData(f2))

    # needs chebfun2: plot(x, y, z, density) draws chebfun2 slices
    @test_broken begin
        dom = [0, 1, 0, 2pi, pi / 4, pi / 2]
        r = chebfun3((r, t, p) -> r, dom)
        t = chebfun3((r, t, p) -> t, dom)
        p = chebfun3((r, t, p) -> p, dom)
        x = r .* cos(t) .* cos(p)
        y = r .* sin(t) .* cos(p)
        z = r .* sin(p)
        density = sin(10 * t) .* cos(10 * r) + 1
        doesNotCrash(() -> plotData(x, y, z, density))
    end
end

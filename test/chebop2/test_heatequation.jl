# Port of tests/chebop2/test_heatequation.m
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: mnorm, _sa_meshgrid as meshgrid
@testset "chebop2/heatequation" begin
    # Check that the solver can do heat equation.
    prefs = chebfunpref()
    tol = 1e10 * prefs.techPrefs.chebfuneps

    # Solution to heat equation should not depend on the time interval.
    d = [-1, 1, 0, 1]; k = 1
    N = chebop2(u -> diff(u, 1, 1) - k * diff(u, 2, 2), d)
    N.dbc = x -> -(x + 1) * (x - 1); N.lbc = 0; N.rbc = 0
    u = N \ 0

    d = [-1, 1, 0, 1.5]; k = 1
    N = chebop2(u -> diff(u, 1, 1) - k * diff(u, 2, 2), d)
    N.dbc = x -> -(x + 1) * (x - 1); N.lbc = 0; N.rbc = 0
    v = N \ 0

    d = [-1, 1, 0, 1]
    x = chebpts(100, d[1:2])
    y = chebpts(100, d[3:4])
    xx, yy = meshgrid(x, y)

    @test mnorm(u(xx, yy) - v(xx, yy), Inf) < 500 * tol

    if isdefined(Chebfun, :pdeset)
        lastcol(uu) = Chebfun.extractColumns(uu, Chebfun.numColumns(uu))
        for (k, d) in ((2, [-1, 1, 0, 1]), (pi, [-1, 1, 0, 1]), (1, [-2, 2, 0, 1]))
            # Do we agree with pde15s on a simple example?
            f = chebfun2((x, t) -> exp(-40 * x^2), d)

            # chebfun/pde15s
            bc = MStruct()
            bc.left = 0
            bc.right = 0
            opts = pdeset("plot", "off")
            uu = pde15s((x, t, u) -> k * diff(u, 2), 0:0.1:1, f(:, 0), bc, opts)

            # chebop2
            N = chebop2(u -> diff(u, 1, 1) - k * diff(u, 2, 2), d)
            N.dbc = f(:, 0); N.lbc = 0; N.rbc = 0
            u = N \ 0

            @test norm(lastcol(uu) - transpose(u(:, 1))) < tol
        end
    else
        for k in 1:3
            @test_broken false   # needs chebop: pde15s, pdeset
        end
    end
end

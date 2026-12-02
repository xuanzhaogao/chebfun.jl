# Port of tests/chebop2/test_advectionDiffusion2.m
using Chebfun, Test, LinearAlgebra, Random
@testset "chebop2/advectionDiffusion2" begin
    # Check advection diffusion equations.
    pref = chebfunpref()
    tol = 1e10 * pref.cheb2Prefs.chebfun2eps

    # Advection-diffusion 2
    N = chebop2(u -> diff(u, 1, 1) - 0.3 * diff(u, 2, 2) - 10 * diff(u, 1, 2), [-1, 1, 0, 0.25])
    N.dbc = chebfun(x -> exp(-10 * x^4 / (1 - x^2)))
    N.lbc = 0
    N.rbc = 0
    u = N \ 0

    if isdefined(Chebfun, :pdeset)
        # chebfun/pde15s
        f = chebfun(x -> exp(-10 * x^4 / (1 - x^2)), [-1, 1])
        bc = MStruct()
        bc.left = 0
        bc.right = 0
        opts = pdeset("plot", "off")
        uu = pde15s((t, x, u) -> 0.3 * diff(u, 2) + 10 * diff(u), 0:0.005:0.25, f, bc, opts)

        k = 1
        for t in 0:0.005:0.25
            @test norm(u(:, t) - transpose(Chebfun.extractColumns(uu, k))) < 2 * tol
            k = k + 1
        end
    else
        @test_broken false   # needs chebop: pde15s, pdeset
    end
end

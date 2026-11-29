# Port of tests/chebop2/test_advectionDiffusion1.m
using Chebfun, Test, LinearAlgebra, Random
@testset "chebop2/advectionDiffusion1" begin
    # Check advection diffusion equations.
    pref = chebfunpref()
    tol = 1e10 * pref.cheb2Prefs.chebfun2eps
    have_chebop = isdefined(Chebfun, :chebop) && isdefined(Chebfun, :linearize) &&
                  isdefined(Chebfun, :pdeset)

    if have_chebop
        # Advection-diffusion 1
        N = chebop2(u -> diff(u, 1, 1) - 0.1 * diff(u, 2, 2) - diff(u, 1, 2), [-2.5, 3, 0, 6])
        N.dbc = chebfun(x -> sin(pi * x), [-2.5, 3])
        N.lbc = (x, u) -> diff(u)
        N.rbc = 0
        u = N \ 0

        # chebfun/pde15s
        f = chebfun(x -> sin(pi * x), [-2.5, 3])
        bc = MStruct()
        bc.left = u -> diff(u)
        bc.right = 0
        opts = pdeset("plot", "off")
        uu = pde15s((t, x, u) -> 0.1 * diff(u, 2) + diff(u), 0:0.1:6, f, bc, opts)

        k = 1
        for t in 0:0.1:6
            @test norm(u(:, t) - transpose(Chebfun.extractColumns(uu, k))) < 10 * tol
            k = k + 1
        end
    else
        # needs chebop: linearize(chebop(bc, dom)) for N.lbc = (x, u) -> diff(u),
        # and pde15s
        @test_broken false
    end
end

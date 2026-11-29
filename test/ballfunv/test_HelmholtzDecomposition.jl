# Port of tests/ballfunv/test_HelmholtzDecomposition.m
using Chebfun, Test, LinearAlgebra
@testset "ballfunv/HelmholtzDecomposition" begin
    pref = chebfunpref()
    tol = 1e6 * pref.techPrefs.chebfuneps

    # needs chebop2: chebop2_bartelsStewart (the Poisson solves of
    # HelmholtzDecomposition, see test/ballfun/test_helmholtz.jl)

    ## Two-component form
    # Example 1 :
    vx = ballfun((x, y, z) -> cos(x * y))
    vy = ballfun((x, y, z) -> sin(x * z))
    vz = ballfun((x, y, z) -> cos(y * z))
    v = ballfunv(vx, vy, vz)
    @test_broken begin
        f, Ppsi, Tpsi = HelmholtzDecomposition(v)
        w = grad(f) + ballfunv_PT2ballfunv(Ppsi, Tpsi)
        norm(v - w) < tol
    end

    # Example 2 :
    f = ballfun((x, y, z) -> cos(y * z))
    P = ballfun((x, y, z) -> cos(x * y))
    T = ballfun((x, y, z) -> sin(x * z))
    v = grad(f) + ballfunv_PT2ballfunv(P, T)
    @test_broken begin
        f, Ppsi, Tpsi = HelmholtzDecomposition(v)
        w = grad(f) + ballfunv_PT2ballfunv(Ppsi, Tpsi)
        norm(v - w) < tol
    end

    ## Three-component form
    # Example 3 :
    vx = ballfun((x, y, z) -> cos(x * y))
    vy = ballfun((x, y, z) -> sin(x * z))
    vz = ballfun((x, y, z) -> cos(y * z))
    v = ballfunv(vx, vy, vz)
    @test_broken begin
        f, Ppsi, Tpsi, phi = HelmholtzDecomposition(v; nargout = 4)
        w = grad(f) + curl(ballfunv_PT2ballfunv(Ppsi, Tpsi)) + grad(phi)
        norm(v - w) < tol
    end

    # Example 4 :
    f = ballfun((x, y, z) -> cos(y * z))
    P = ballfun((x, y, z) -> cos(x * y))
    T = ballfun((x, y, z) -> sin(x * z))
    v = grad(f) + ballfunv_PT2ballfunv(P, T)
    @test_broken begin
        f, Ppsi, Tpsi, phi = HelmholtzDecomposition(v; nargout = 4)
        w = grad(f) + curl(ballfunv_PT2ballfunv(Ppsi, Tpsi)) + grad(phi)
        norm(v - w) < tol
    end
end

# Port of tests/ballfunv/test_HelmholtzDecomposition.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "ballfunv/HelmholtzDecomposition" begin
    pref = chebfunpref()
    tol = 1e6 * pref.techPrefs.chebfuneps

    ## Two-component form
    # Example 1 :
    vx = ballfun((x, y, z) -> cos(x * y))
    vy = ballfun((x, y, z) -> sin(x * z))
    vz = ballfun((x, y, z) -> cos(y * z))
    v = ballfunv(vx, vy, vz)
    @test begin
        f, Ppsi, Tpsi = HelmholtzDecomposition(v)
        w = grad(f) + ballfunv_PT2ballfunv(Ppsi, Tpsi)
        norm(v - w) < tol
    end

    # Example 2 :
    f = ballfun((x, y, z) -> cos(y * z))
    P = ballfun((x, y, z) -> cos(x * y))
    T = ballfun((x, y, z) -> sin(x * z))
    v = grad(f) + ballfunv_PT2ballfunv(P, T)
    @test begin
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
    @test begin
        f, Ppsi, Tpsi, phi = HelmholtzDecomposition(v; nargout = 4)
        w = grad(f) + curl(ballfunv_PT2ballfunv(Ppsi, Tpsi)) + grad(phi)
        norm(v - w) < tol
    end

    # Example 4 :
    f = ballfun((x, y, z) -> cos(y * z))
    P = ballfun((x, y, z) -> cos(x * y))
    T = ballfun((x, y, z) -> sin(x * z))
    v = grad(f) + ballfunv_PT2ballfunv(P, T)
    @test begin
        f, Ppsi, Tpsi, phi = HelmholtzDecomposition(v; nargout = 4)
        w = grad(f) + curl(ballfunv_PT2ballfunv(Ppsi, Tpsi)) + grad(phi)
        norm(v - w) < tol
    end
end

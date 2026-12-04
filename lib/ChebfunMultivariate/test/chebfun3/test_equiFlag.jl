# Port of tests/chebfun3/test_equiFlag.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/equiFlag" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb3Prefs.chebfun3eps
    ndgrid3(x, y, z) = ([x[i] for i in eachindex(x), j in eachindex(y), k in eachindex(z)],
                        [y[j] for i in eachindex(x), j in eachindex(y), k in eachindex(z)],
                        [z[k] for i in eachindex(x), j in eachindex(y), k in eachindex(z)])

    function check(ff, dom)
        x = ChebfunCore.linspace(dom[1], dom[2], 100)
        y = ChebfunCore.linspace(dom[3], dom[4], 100)
        z = ChebfunCore.linspace(dom[5], dom[6], 100)
        xx, yy, zz = ndgrid3(x, y, z)
        T = ff.(xx, yy, zz)
        f = chebfun3(ff, dom)
        g = chebfun3(T, dom, "equi")
        return norm(f - g) < tol
    end

    ff = (x, y, z) -> cos(x + y + z)
    @test check(ff, [-1, 1, -1, 1, -1, 1])
    @test check(ff, [-1, 2, -2, 1, -3, 0])

    ff = (x, y, z) -> cos(x + 2y + 3z)
    @test check(ff, [-1, 2, -2, 1, -3, 0])

    h = 1e-2
    @test check(ff, [1 - h, 1 + h, 1 - 2h, 1 + 2h, 1 - 3h, 1 + 3h])
end

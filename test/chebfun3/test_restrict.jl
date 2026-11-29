# Port of tests/chebfun3/test_restrict.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun3/restrict" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb3Prefs.chebfun3eps
    ff = (x, y, z) -> exp(x / 2 + y) + cos(x + z^2)
    dom = [-3, -2, -1, 1, 2, 3]
    f = chebfun3(ff, dom)
    # (MATLAB f{a,b,c,d,e,g} is subsref(f, "{}", a, b, c, d, e, g).)
    val = subsref(f, "{}", -2.5, -2.5, 0, 0, 2.5, 2.5)  # should be ff(-2.5, 0, 2.5)
    @test abs(val - ff(-2.5, 0, 2.5)) < tol

    f1D = subsref(f, "{}", dom[1], dom[2], 0, 0, 2.5, 2.5)
    exact = chebfun(x -> ff(x, 0, 2.5), dom[1:2])
    @test norm(f1D - exact) < tol

    f1D = subsref(f, "{}", dom[1], dom[1], dom[3], dom[4], dom[5], dom[5])
    exact = chebfun(y -> ff(dom[1], y, dom[5]), dom[3:4])
    @test norm(f1D - exact) < tol

    f1D = subsref(f, "{}", dom[1], dom[1], dom[3], dom[3], dom[5], dom[6])
    exact = chebfun(z -> ff(dom[1], dom[3], z), dom[5:6])
    @test norm(f1D - exact) < tol

    # needs chebfun2: chebfun2 constructor and outer products
    @test_broken begin
        f2D = subsref(f, "{}", dom[1], dom[1], dom[3], dom[4], dom[5], dom[6])
        exact = chebfun2((y, z) -> ff(dom[1], y, z), dom[3:6])
        norm(f2D - exact) < tol
    end
    @test_broken begin
        f2D = subsref(f, "{}", dom[1], dom[2], dom[3], dom[3], dom[5], dom[6])
        exact = chebfun2((x, z) -> ff(x, dom[3], z), [dom[1:2]; dom[5:6]])
        norm(f2D - exact) < tol
    end
    @test_broken begin
        f2D = subsref(f, "{}", dom[1], dom[2], dom[3], dom[4], dom[5], dom[5])
        exact = chebfun2((x, y) -> ff(x, y, dom[5]), dom[1:4])
        norm(f2D - exact) < tol
    end

    newDom = [-2.75, -2.25, -0.5, 0.5, 2.25, 2.75]
    g = subsref(f, "{}", newDom...)
    exact = chebfun3((x, y, z) -> ff(x, y, z), newDom)
    @test norm(g - exact) < tol

    newDom = dom / 2
    @test_throws Exception subsref(f, "{}", newDom...)

    # restrict is the function behind f{...}:
    val = restrict(f, [-2.5, -2.5, 0, 0, 2.5, 2.5])
    exact = ff(-2.5, 0, 2.5)
    @test abs(val - exact) < tol
end

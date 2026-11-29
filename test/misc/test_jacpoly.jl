# Port of tests/misc/test_jacpoly.m
# (MATLAB feval(J, .1).' of an array-valued J is vec(feval(J, 0.1)).)
using Chebfun, Test, LinearAlgebra

@testset "misc/jacpoly" begin
    pref = chebfunpref()

    # TODO: We simply test against some values from V4. This should be improved.

    tol = 1e-14

    # needs core: restrict (jacpoly calls restrict(p, dom))
    @test_broken begin
        J = jacpoly(0:3, 0.1, -0.3)
        Jx = vec(feval(J, 0.1))
        v4 = [1.000000000000000
              0.290000000000000
              -0.413700000000000
              -0.254186000000000]
        err1 = norm(Jx - v4, Inf)
        err1 < tol
    end

    # needs core: restrict (jacpoly calls restrict(p, dom))
    @test_broken begin
        J = jacpoly(0:3, 0.1, -0.3, [0, 3])
        Jx = vec(feval(J, 0.1))
        v4 = [1.000000000000000
              -0.640000000000000
              0.442244444444444
              -0.2715069629629630]
        err2 = norm(Jx - v4, Inf)
        err2 < tol
    end

    # needs core: restrict (jacpoly calls restrict(p, dom))
    @test_broken begin
        J = jacpoly([0, 2, 3], -0.25, -0.25)
        C = chebcoeffs(J)
        tru = [1 0.109375 0
               0 0 0.150390625
               0 0.546875 0
               0 0 0.451171875]
        (size(C) == size(tru)) && (norm(vec(C) - vec(tru)) < tol)
    end
end
